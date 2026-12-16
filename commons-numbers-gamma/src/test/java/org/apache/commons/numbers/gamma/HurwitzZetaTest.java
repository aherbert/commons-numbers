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

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Comparator;
import java.util.Locale;
import java.util.SplittableRandom;
import java.util.TreeSet;
import java.util.concurrent.ThreadLocalRandom;
import java.util.function.BiFunction;
import java.util.function.BooleanSupplier;
import java.util.function.DoubleBinaryOperator;
import java.util.function.DoublePredicate;
import java.util.function.DoubleSupplier;
import java.util.function.DoubleUnaryOperator;
import java.util.function.IntSupplier;
import java.util.function.LongToDoubleFunction;
import java.util.stream.IntStream;
import java.util.stream.Stream;
import org.apache.commons.math3.optim.MaxEval;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;
import org.apache.commons.math3.optim.univariate.BrentOptimizer;
import org.apache.commons.math3.optim.univariate.SearchInterval;
import org.apache.commons.math3.optim.univariate.UnivariateObjectiveFunction;
import org.apache.commons.math3.optim.univariate.UnivariatePointValuePair;
import org.apache.commons.numbers.core.DD;
import org.apache.commons.numbers.core.DDMath;
import org.apache.commons.numbers.fraction.BigFraction;
import org.apache.commons.numbers.rootfinder.BrentSolver;
import org.apache.commons.rng.sampling.distribution.AliasMethodDiscreteSampler;
import org.apache.commons.rng.sampling.distribution.SharedStateDiscreteSampler;
import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Assumptions;
import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.EnumSource;
import org.junit.jupiter.params.provider.MethodSource;
import org.junit.jupiter.params.provider.ValueSource;

/**
 * Test the {@link HurwitzZeta} function.
 *
 * <p>This class contains a test implementation for the Euler-Maclaurin formula which can
 * be configured using an evaluation context. This changes the number of terms in the
 * series summation (N); the power function used for the terms; and methods to compute the
 * tail series. Test fixtures exist to run reference data for different contexts to output
 * the precision. These are disabled but can be used to benchmark any changes to the zeta
 * implementation. The final implementation has been chosen using options that achieve a
 * consistent low maximum and root mean squared error across various test data.
 *
 * <p>Test fixtures used to generate the data are also provided. The evaluation of
 * zeta(s, a) on the test data was performed using variable precision implementations in
 * MATLAB 2026a; or Python's mpmath 1.4.1. Note that mpmath was preferred as the software is
 * freely available. In some cases mpmath does not converge (it computes different results
 * in the first 15 digits when the number of digits of precision is changed between 30 and
 * 100). When the java implementation failed on test cases the data was either recomputed
 * with higher digits of precision; the reference implementation changed; and/or cases
 * cross verified using WolframAlpha HurwitzZeta online evaluator and cases updated to the
 * consensus.
 *
 * <p>The Euler-Maclaurin formula integrals are valid for (a+N) above zero, and evaluation
 * is more stable when (a+N) is many integers above 0. Evaluation of the zeta function
 * with negative argument {@code a} requires summation of (a+k)^-s until (a+k) is
 * positive. This sum can be added to the zeta evaluation for the positive (a+k). When the
 * power term is negative the sum of terms for (a+k) below zero is negative and
 * cancellation occurs. This class contains a BigDecimal and double-double (DD) test
 * implementation that sums the terms in extended precision to reduce cancellation. This
 * is possible as the power term s for negative a must be an integer, otherwise the zeta
 * result is complex which this implementation does not support. Both BigDecimal and DD
 * support the power function with an integer exponent, and can compute values that
 * overflow or underflow a double.
 *
 * <p>Cases of extreme cancellation occurs at the roots of the function. A test fixture
 * is provided that searches for roots and saves the (s, a) cases for reference evaluation.
 * These cases require a double-double implementation to evaluate. Using the double implementation
 * the cancellation can be so large that the result may have no correct bits.
 *
 * <p>Relation to polygamma
 *
 * <p>The Hurwitz zeta function is related to the polygamma function (psi) for positive integer
 * n != 0 (which is the digamma function). A reflection formula exists for polygamma:
 *
 * <pre>
 * psi(n, x) = (-1)^(n+1) n! zeta(n+1, x)
 *
 *                                           d^n cot(pi x)
 * psi(n, 1-x) = (-1)^(n) psi(n, x) + (-1)^n -------------
 *                                              d x^n
 * </pre>
 *
 * <p>Where [ d^n cot(pi x) / d x^n ] is the n-th partial derivative of cot(pi x)
 * (cos(pi x) / sin(pi x)).
 * This derivative can be tabulated for small n and has a general form for large n (see
 * <a href="https://www.boost.org/doc/libs/latest/libs/math/doc/html/math_toolkit/sf_gamma/polygamma.html">
 * Boost Polygamma documentation</a>). No attempt was made to use a polygamma reflection
 * for negative arguments. The derivative of the cot function would be increasingly
 * imprecise with large n when implemented using double precision trigonometric functions.
 */
class HurwitzZetaTest {
    /** Seed for data generation. */
    private static final long SEED = 6516587940839803692L;
    /** Table used to create a histogram of the number of steps to converge the sum series.
     * Used in the test zeta implementation. */
    private static final int[] N = new int[107];
    /** Table used to create a histogram of the number of steps to converge the tail series.
     * Used in the test zeta implementation. */
    private static final int[] M = new int[107];
    /** Retain the number of terms used from the tail series in the test implementation. */
    private static int lastM = 0;
    /** The exit k (number of forward terms) of the last BigDecimal zeta evaluation. */
    private static int lastN;
    /** Set if the last BigDecimal zeta evaluation used the remainder exit. */
    private static boolean lastRemainderExit;
    /** Count of forward power terms computed with the standard power after the
     * series power switch. Used for testing. */
    private static int lastSwitchedTerms;
    /** Enable the remainder exit in the DD zeta. Used for testing. */
    private static boolean ddRemainderExit = true;
    /** Counts of the DD zeta exits: single term, remainder, tail converged, tail forced.
     * Used for testing. */
    private static final long[] DD_EXIT_COUNT = new long[4];
    /** Counts of the DD zeta remainder exit (index 0) and tail exits (index 1) by k.
     * Used for testing. */
    private static final long[][] DD_EXIT_K = new long[2][32];
    /** Counts of the BigDecimal zeta exits: remainder, tail converged, tail forced.
     * Used for testing. */
    private static final long[] BD_EXIT_COUNT = new long[3];
    /** ln(2). */
    private static final double LN2 = Math.log(2);
    /** One half. */
    private static final BigDecimal BD_HALF = new BigDecimal("0.5");
    /** Math context for low precision estimates. */
    private static final MathContext MC_ESTIMATE = new MathContext(10);
    /** Filenames of resources used for the test zeta function. */
    private static final String[] TEST_RESOURCES = {
//        "hzeta_s1_4_a1_8.csv",
//        "hzeta_s1_4_a8_32.csv",
//        "hzeta_s1_4_a32_2147483648.csv",
//        "hzeta_s1_4_a0_1.csv",
//        "hzeta_s1_4_a1e-16_1e-14.csv",
//        "hzeta_s4_32_a1_8.csv",
//        "hzeta_s1_19_a2147483648_10000000000000000.csv",
        "hzeta_domain_2p-1022.csv",
        "hzeta_domain_2p-1075.csv",
        // a < 1
        "hzeta_rs_domain_a0_1m2p-53_2p108_2p-1075.csv",
        "hzeta_rs_domain_sm1_a0_1m2p-53_2p108_2p-1075.csv",
        "hzeta_rs_domain_1ma_a0_1m2p-53_2p108_2p-1075.csv",
        "hzeta_rs_domain_sm1_1ma_a0_1m2p-53_2p108_2p-1075.csv",
        "hzeta_rs_domain_sm1_1ma_s1p2p-52_1p2p-44_a2p-1_1m2p-53_2p108_2p-1075.csv",
        // a < 1 where zeta = a^-s: between the 2^1024 and 2^108 contours ((s, a), (s, 1-a),
        // (s-1, a)); above the overflow contour (2^1100 to 2^1024); and s > 2^32 (2^108 to 2^0)
        "hzeta_rs_domain_2p1024_2p108.csv",
        "hzeta_rs_domain_1ma_a2p-1_1m2p-53_2p1024_2p108.csv",
        "hzeta_rs_domain_sm1_2p1024_2p108.csv",
        "hzeta_rs_domain_2p1100_2p1024.csv",
        "hzeta_rs_domain_1ma_s2p32_max_a2p-1_1m2p-53_2p108_2p0.csv",
        // Overflow contour zeta(s, a) ~ 2^1024
        "hzeta_2p1024.csv",
    };
    /** Filenames of resources used for the extended precision zeta function using integer s
     * and a in the expected range for the negative a use case. This requires {@code 0 < a < 1}
     * and {@code a ~ 2N}. Uses small s. When s is large the power series is strongly converging
     * for {@code 0 < a < 1}, and the term very small for {@code a ~ 2N} so it does not impact
     * the final result. */
    private static final String[] INT_TEST_RESOURCES = {
        // a -> 1 so that the initial term approaches the smallest magnitude (1.0), and is
        // the closest magnitude to remaining terms below 1.0.
        "hzeta_is2_11_a1_1.csv",
        // a ~ 2N
        "hzeta_is2_11_a40_41.csv",
    };
    /** Filenames of resources used for the extended precision zeta function using integer s.
     * Includes {@link #INT_TEST_RESOURCES} and contains data where s ~ a to test convergence
     * of the tail series in extended precision. */
    private static final String[] EXT_INT_TEST_RESOURCES = {
        "hzeta_is2_11_a1_1.csv",
        "hzeta_is2_11_a40_41.csv",
        // Data with s ~ a to test tail convergence
        "hzeta_s9_1075_tail.csv",
        "hzeta_s9_1837_tail.csv",
        "hzeta_s15_1128_tail.csv",
        "hzeta_is_2p-1075.csv",
    };
    /** Filenames of resources containing samples from the domain {@code a < 0} (integer s)
     * where zeta(s, a) is finite (testDataNegativeDomain). Every evaluation uses the two terms
     * closest to the pole at the nearest integers, {@code u} and {@code 1 - u} in (0, 1), so
     * the domain is not divided at |a| = 1 as for {@code a > 0}; the |a| < 1 files only use
     * densities suited to the region next to the pole at 0.
     * Note: The |a| > 1 sample is split by reference source (see the file headers). */
    private static final String[] DOMAIN_NA_RESOURCES = {
        // log-uniform s in [2, 1023]; |a| in (1, 2^52) uniform in bits(|a|)
        "hzeta_negd_s2_1023_na1_2p52_finite_sum.csv",
        "hzeta_negd_s2_1023_na1_2p52_finite_matlab.csv",
        "hzeta_negd_s2_1023_na1_2p52_finite_refl.csv",
        // |a| in (0, 1): densities uniform in bits(|a|) and bits(1 - |a|); more than one
        // significant term; then only the term closest to the pole is significant
        "hzeta_negd_s2_1023_na0_1_multi.csv",
        "hzeta_negd_s2_1023_na0_1_1ma_multi.csv",
        "hzeta_negd_s2_1023_na0_1_single.csv",
        "hzeta_negd_s2_1023_na0_1_1ma_single.csv",
    };
    /** Filenames of resources containing samples from the domain {@code a < 0} (odd s)
     * with a uniform spread of the cancellation next to non-half-integer roots and
     * half-integer roots (testDataNegativeCancellation). */
    private static final String[] DOMAIN_NA_CANCELLATION_ODD_RESOURCES = {
        // |a| first (uniform in bits), then c: high cancellation at small |a|
        "hzeta_negc_s3_21_na0.5_65536_root.csv",
        "hzeta_negc_s3_21_na0.5_65536_half.csv",
        "hzeta_negc_s23_1067_na0.5_65536_root.csv",
        "hzeta_negc_s23_1067_na0.5_65536_half.csv",
        // c first (uniform for each s), then |a| where c is reachable (to 2^52). Split by
        // reference source (sum, MATLAB, reflection; see the file headers).
        "hzeta_negc_s3_21_na0.5_2p52_c_root_sum.csv",
        "hzeta_negc_s3_21_na0.5_2p52_c_half_sum.csv",
        "hzeta_negc_s3_21_na0.5_2p52_c_half_matlab.csv",
        "hzeta_negc_s23_1067_na0.5_2p52_logs_c_root_sum.csv",
        "hzeta_negc_s23_1067_na0.5_2p52_logs_c_half_sum.csv",
        "hzeta_negc_s23_1067_na0.5_2p52_logs_c_half_matlab.csv",
        "hzeta_negc_s23_1067_na0.5_2p52_logs_c_half_refl.csv",
    };
    /** Filenames of resources containing samples from the domain {@code a < 0} (integer s)
     * with a uniform spread of the cancellation (odd s; {@link #DOMAIN_NA_CANCELLATION_ODD_RESOURCES})
     * or of the balance rho = log2(P/N) of the two sides of the series (even s)
     * (testDataNegativeCancellation). */
    private static final String[] DOMAIN_NA_CANCELLATION_RESOURCES = Stream.concat(
        Arrays.stream(DOMAIN_NA_CANCELLATION_ODD_RESOURCES),
        Stream.of("hzeta_negc_s2_64_na0.5_65536_even.csv",
            // |a| limited by the resolution of rho (to 2^52)
            "hzeta_negc_s2_1020_na0.5_2p52_logs_c_even_sum.csv",
            "hzeta_negc_s2_1020_na0.5_2p52_logs_c_even_matlab.csv",
            "hzeta_negc_s2_1020_na0.5_2p52_logs_c_even_refl.csv")).toArray(String[]::new);
    /** Filenames of resources containing special points of the domain {@code a < 0} (integer s)
     * (testDataNegativeSpecial, testDataNegativeSpecialSet). Split by reference source (see the
     * file headers). */
    private static final String[] DOMAIN_NA_SPECIAL_RESOURCES = {
        // Results near the overflow threshold: log2|zeta| uniform in [1020, 1025]
        "hzeta_negs_overflow_s2_1067_b1020_1025_sum.csv",
        "hzeta_negs_overflow_s2_1067_b1020_1025_matlab.csv",
        "hzeta_negs_overflow_s2_1067_b1020_1025_refl.csv",
        // Exact half-integers (odd s to 1851): log2 zeta uniform in [-1085, -1000]
        // (normal, sub-normal and zero results)
        "hzeta_negs_half_s3_1851_b-1085_-1000_sum.csv",
        "hzeta_negs_half_s3_1851_b-1085_-1000_matlab.csv",
        // Exact half-integers (odd s to 1851): |a| uniform in bits to 2^52; log2 zeta >= -1085
        "hzeta_negs_halfsweep_s3_1851_b-1085_sum.csv",
        "hzeta_negs_halfsweep_s3_1851_b-1085_matlab.csv",
        // Even s near overflow at half-integers (to 2^52 - 1/2) and their neighbouring doubles
        "hzeta_negs_evenhalf_s1000_1024_sum.csv",
        "hzeta_negs_evenhalf_s1000_1024_matlab.csv",
        "hzeta_negs_evenhalf_s1000_1024_refl.csv",
        // Quarter-integers in [2^50, 2^51)
        "hzeta_negs_quarter_s2_511_matlab.csv",
        "hzeta_negs_quarter_s2_511_refl.csv",
        // The doubles either side of -1/2 (closest approach to a half-integer), all s
        "hzeta_negs_halfnb_s2_1067.csv",
    };
    /** Filenames of resources containing the roots of the zeta function for {@code a < 0}
     * (integer s) (testDataZetaRoots). */
    private static final String[] DOMAIN_NA_ROOTS_RESOURCES = {
        "hzeta_root_s3_21_na2b0_2b6.csv",
        "hzeta_root_s23_1067_na2b0_2b6.csv",
        "hzeta_root_s3_25_na2b7_2b11.csv",
        "hzeta_root_s3_21_na2b12_2b14.csv",
        "hzeta_root_s3_3_na2b15_2b15.csv",
    };
    /** Filenames of resources used for zeta function using sub-normal terms. */
    private static final String[] SUB_NORMAL_RESOURCES = {
        "hzeta_s20_1024_ap9_subnormal1023.csv",
        "hzeta_s20_1024_ap1_subnormal1040.csv",
        "hzeta_s20_1024_ap1_subnormal1053.csv",
        "hzeta_s20_1024_ap0.1_subnormal1073.csv",
        // Sub-normal contours
        "hzeta_2p-1020.csv",
        "hzeta_2p-1021.csv",
        "hzeta_2p-1022.csv",
        "hzeta_2p-1023.csv",
        "hzeta_2p-1049.csv",
        "hzeta_2p-1065.csv",
        "hzeta_2p-1075.csv",
    };
    /** Filenames of resources used for zeta function using the regions of the
     * domain (s, a).
     * Note: These files are reused to sample from the domain in the JMH
     * performance test (ZetaPerformance in the examples-jmh module). */
    private static final String[] DOMAIN_RESOURCES = {
        "hzeta_domain_2p-1022.csv",
        "hzeta_domain_2p-1075.csv",
        // Samples from testDataWithinDomainReal. a in [1, 2^53]: densities uniform in
        // (bits(s), bits(a)), (bits(s-1), bits(a)), (bits(s), bits(a-1)), (bits(s-1), bits(a-1))
        "hzeta_rs_domain_a1_2p53_2p-1075.csv",
        "hzeta_rs_domain_sm1_a1_2p53_2p-1075.csv",
        "hzeta_rs_domain_am1_a1_2p53_2p-1075.csv",
        "hzeta_rs_domain_sm1_am1_a1_2p53_2p-1075.csv",
        // a > 2^53
        "hzeta_rs_domain_a2p53_max_2p-1075.csv",
        "hzeta_rs_domain_sm1_a2p53_max_2p-1075.csv",
    };
    /** Filenames of resources containing samples from the domain {@code a < 1}.
     * Note: The first file is reused to sample from the domain in the JMH
     * performance test (ZetaPerformance in the examples-jmh module). */
    private static final String[] DOMAIN_A01_RESOURCES = {
        // Samples from testDataWithinDomainReal between the 2^108 and 2^-1075 contours.
        // Densities uniform in (bits(s), bits(a)), (bits(s-1), bits(a)), (bits(s), bits(1-a)),
        // (bits(s-1), bits(1-a)); then the pole: s-1 in [2^-52, 2^-44], a in [0.5, 1)
        "hzeta_rs_domain_a0_1m2p-53_2p108_2p-1075.csv",
        "hzeta_rs_domain_sm1_a0_1m2p-53_2p108_2p-1075.csv",
        "hzeta_rs_domain_1ma_a0_1m2p-53_2p108_2p-1075.csv",
        "hzeta_rs_domain_sm1_1ma_a0_1m2p-53_2p108_2p-1075.csv",
        "hzeta_rs_domain_sm1_1ma_s1p2p-52_1p2p-44_a2p-1_1m2p-53_2p108_2p-1075.csv",
        // Not covered by the band: zeta(s, a) = a^-s (testDataWithinPowerBand): above 2^108 to
        // overflow ((s, a), (s, 1-a), (s-1, a)); above overflow; s > 2^32 (2^108 to 2^0)
        "hzeta_rs_domain_2p1024_2p108.csv",
        "hzeta_rs_domain_1ma_a2p-1_1m2p-53_2p1024_2p108.csv",
        "hzeta_rs_domain_sm1_2p1024_2p108.csv",
        "hzeta_rs_domain_2p1100_2p1024.csv",
        "hzeta_rs_domain_1ma_s2p32_max_a2p-1_1m2p-53_2p108_2p0.csv",
    };
    /** Filenames of resources used for zeta function using the regions of the
     * domain (s, a) for integer s. */
    private static final String[] DOMAIN_INT_RESOURCES = {
        "hzeta_is2_1837_2p108_2p-1075.csv",
        "hzeta_is2_1837_2p108_2p-1075_eq.csv",
    };

    // For the configurable double implementation these constants are from the main class

    /** Asymptotic threshold for large {@code a}. Used when {@code a + N} is not accurate.
     * Equal to 2^53. Configurable N should be subtracted from this value. */
    private static final double LARGE_APN = 1L << 53;
    /** Threshold used when {@code a < 1} where {@code a^-s} == zeta(s, a) with the smallest supported
     * {@code s = 1 + 2^-52}. Set using zeta(s, 1) * 2^54. No possible evaluation of
     * all remaining terms for any s could be added to {@code a^-s} when {@code a < 1}.
     *
     * <p>Approximately equal to 2^106 thus remaining terms (all less than 1) cannot be added in
     * double-double precision. */
    private static final double LARGE_T0 = 8.11296384146066920939820185959e+31;
    /** Downscale to use on the initial rising factorial tail term (always above 1).
     * Equal to 2^-1022 * 2^106 = 2^-916. */
    private static final double DOWNSCALE_916 = 0x1.0p-916;
    /** Downscale to use on the final sum.
     * Equal to 2^-106 */
    private static final double DOWNSCALE_106 = 0x1.0p-106;
    /** Upscale to use on the initial probability tail term (always below 1).
     * Multiplicative inverse of Double.MIN_NORMAL: 2^1022. */
    private static final double UPSCALE_1022 = 0x1.0p1022;
    /** Upscale to use on asymptotic approximation. Equal to 2^916. */
    private static final double UPSCALE_916 = 0x1.0p916;
    /** Upscale to use on the sum before scaled tail computation. Allows convergence
     * on a normal number using a sum of normal terms.
     * Multiplicative inverse of DOWNSCALE2: 2^106. */
    private static final double UPSCALE_106 = 0x1.0p106;
    /** Threshold below which a double-double product with a double result is computed
     * using scaling. The low part of the product must not be sub-normal: the result must
     * be above approximately 2^-1074 * 2^106 = 2^-968. Equal to 2^-958 (a margin of 2^10). */
    private static final double DD_PRODUCT_THRESHOLD = 0x1.0p-958;
    /** Threshold for large {@code s} where {@code zeta(s, a) = a^-s} in double precision
     * for all {@code a > 0}.
     *
     * <p>The remainder of the series after the first term is bounded:
     * <pre>
     * sum_{k>=1} (a+k)^-s <= (a+1)^-s * (1 + (a+1) / (s-1))
     * </pre>
     * <p>Relative to {@code a^-s} this is largest for the largest {@code a} with a
     * non-zero result, {@code a^-s >= 2^-1074}: {@code a = 2^(1074/s)}. Smaller {@code a}
     * (including {@code a <= 1}) have a smaller relative remainder. Solving for a
     * remainder below {@code 2^-54 * a^-s} (half an ulp) gives {@code s >= 344.17}.
     * A value of 350 has a remainder below {@code 2^-56.8 * a^-s} (maximum
     * {@code a = 8.39}). If {@code a^-s} underflows to zero ({@code a^-s < 2^-1075})
     * the same bound limits the remainder to below {@code 2^-1131} for {@code s >= 350},
     * so zero is also the correctly rounded result. */
    private static final double SINGLE_TERM_S = 350;
    /** Threshold below which a power term is computed using a split power to avoid
     * sub-normal loss of precision: {@code x^y = x^(y/2) * 2^1022 * x^(y/2)}. The
     * zeta sum is then scaled by 2^1022. Equal to 2^-1022 ({@link Double#MIN_NORMAL}).
     *
     * <p>A single {@code Math.pow} is accurate to 1 ulp but in the sub-normal range the
     * ulp is fixed at 2^-1074: relative precision halves for each binade below 2^-1022.
     * The split power has the error of two pow calls and a multiply but no loss of
     * precision. For a single term the crossover is between 2^-1024 and 2^-1022.
     * However this threshold also decides if the entire sum (later terms, I and the tail)
     * is scaled. A lower threshold leaves smaller terms in sub-normal precision.
     * Testing on the reference data (2^-1022, 2^-1023 and 2^-1024) found 2^-1022
     * equal or better in all cases; lower thresholds increased the max error
     * (e.g. 1.26 to 1.68 ulp on results ~2^-1022). */
    private static final double SCALED_SUM_THRESHOLD = Double.MIN_NORMAL;

    /**
     * Flag set when reporting to the console. Used for testing.
     * If negative no output is printed.
     *
     * <p>Some test fixtures will exercise the testing code. When no reporting
     * is configured then the test will still run but with a subset of the
     * cases. This ensures test code is asserted but without excessive runtimes.
     */
    private static int reporting = 0;

    /**
     * Precomputed factors for {@code k}-th element of the tail function {@code T}.
     * Uses {@code 2k!} divided by Bernoulli number {@code B_2k}.
     * Precomputed for use in test implementations.
     * Note: Prefix R is for reciprocal and this must be used with division.
     */
    private static final double[] RF = {
        12.0,
        -720.0,
        30240.0,
        -1209600.0,
        4.790016E7,
        -1.8924375803183792E9,
        7.47242496E10,
        -2.950130727918164E12,
        1.1646782814350067E14,
        -4.597978722407473E15,
        1.81521054019435456E17,
        -7.1661652561756672E18,
        2.82908877253043E20,
        -1.1168794925000445E22,
        4.4092635141854666E23,
        -1.7407074646225822E25,
        6.872037622739274E26,
        -2.7129717107520044E28,
        1.0710383014704457E30,
        -4.228289733582729E31,
        1.669261878547101E33,
        -6.589981753232787E34,
        2.6016205165923062E36,
        -1.0270786120209628E38,
        4.054743835786749E39,
        -1.6007487042788347E41,
        6.319502582715391E42,
        -2.4948396201225357E44,
        9.849232037909393E45,
        -3.888320954748035E47,
        1.535047584313167E49,
        -6.060124957607529E50,
        2.3924414381101893E52,
        -9.444980218768351E53,
        3.728728733414322E55,
        -1.4720431007109737E57,
        5.811393226148101E58,
        -2.2942460864500874E60,
        9.057320508803927E61,
        -3.575686814230726E63,
        1.4116245727459505E65,
        -5.5728704383437275E66,
        2.2000810641991213E68,
        -8.685571901589203E69,
        3.428926346636115E71,
        -1.3536858624708422E73,
        5.344137578373867E74,
        -2.10978095054183E76,
        8.329081341920855E77,
        -3.288189514770133E79,
        1.2981251882636475E81,
        -5.124792828500739E82,
        2.023187114193683E84,
        -7.9872225785893E85,
        3.1532290845650105E87,
        -1.2448449460266318E89,
        4.914450863191316E90,
        -1.9401474347316165E92,
        7.659395064235756E93,
        -3.023807969426533E95,
        1.1937515377240477E97,
        -4.71274217221138E98,
        1.8605160353622745E100,
        -7.345022900363532E101,
        2.899698813741201E103,
        -1.14475520695735E105,
        4.519312411502489E106,
        -1.7841530266585092E108,
        7.0435538256502885E109,
        -2.780683593477915E111,
        1.097769881289064E113,
        -4.333821780701556E114,
        1.71092426081396E116,
        -6.754458245784006E117,
        2.6665532331825656E119,
        -1.0527130210383084E121,
        4.155944426209505E122,
        -1.640701095984005E124,
        6.4772283031183474E125,
        -2.557107238692696E127,
        1.0095054742823555E129,
        -3.985367868760375E130,
        1.5733601702991004E132,
        -6.211376984513082E133,
        2.4521533449270183E135,
        -9.680713378095076E136,
        3.8217924544852726E138,
        -1.5087831851535177E140,
        5.956437265792312E141,
        -2.351507178131059E143,
        9.283378237790206E144,
        -3.664930828506856E146,
        1.4468566973887733E148,
        -5.7119612913175405E149,
        2.2549919319855863E151,
        -8.902351318538374E152,
        3.5145074301396E154,
        -1.387471920006682E156,
        5.47751958723434E157,
        -2.1624380570088485E159,
        8.53696326581506E160,
        -3.37025800880906E162,
        1.3305245310619423E164,
        -5.252700307010521E165,
        2.0736829627069785E167,
        -8.186572198078725E168,
    };

    /**
     * Precomputed factors for {@code k}-th element of the tail function {@code T}.
     * Uses Bernoulli number {@code B_2k} divided by {@code 2k!}.
     * Precomputed for use in test implementations.
     * This is the inverse of table {@link #M}.
     */
    private static final double[] F = {
        0.08333333333333333,
        -0.001388888888888889,
        3.306878306878307E-5,
        -8.267195767195768E-7,
        2.08767569878681E-8,
        -5.284190138687493E-10,
        1.3382536530684679E-11,
        -3.3896802963225827E-13,
        8.586062056277845E-15,
        -2.174868698558062E-16,
        5.5090028283602295E-18,
        -1.3954464685812522E-19,
        3.534707039629467E-21,
        -8.953517427037546E-23,
        2.267952452337683E-24,
        -5.744790668872202E-26,
        1.455172475614865E-27,
        -3.6859949406653103E-29,
        9.336734257095045E-31,
        -2.36502241570063E-32,
        5.990671762482134E-34,
        -1.5174548844682903E-35,
        3.843758125454189E-37,
        -9.736353072646691E-39,
        2.466247044200681E-40,
        -6.247076741820743E-42,
        1.5824030244644914E-43,
        -4.008273685948936E-45,
        1.0153075855569557E-46,
        -2.5718041582418717E-48,
        6.514456035233815E-50,
        -1.6501309906896525E-51,
        4.179830628539476E-53,
        -1.058763466770291E-54,
        2.6818791912607708E-56,
        -6.793279351107421E-58,
        1.7207577616681404E-59,
        -4.358730329348894E-61,
        1.1040792903684666E-62,
        -2.7966655133781345E-64,
        7.084036501679471E-66,
        -1.794407408289224E-67,
        4.545287063611096E-69,
        -1.1513346631982051E-70,
        2.9163647710923614E-72,
        -7.387238263497337E-74,
        1.8712093117637953E-75,
        -4.739828557761799E-77,
        1.2006125993354507E-78,
        -3.0411872415142924E-80,
        7.703417274705106E-82,
        -1.951298390909883E-83,
        4.942696565159462E-85,
        -1.2519996659171848E-86,
        3.1713522017635153E-88,
        -8.033128970735334E-90,
        2.0348153391661465E-91,
        -5.154247466447474E-93,
        1.3055861352149468E-94,
        -3.307088314175091E-96,
        8.376952560049092E-98,
        -2.1219068717497136E-99,
        5.37485289561228E-101,
        -1.3614661432172069E-102,
        3.448634027993399E-104,
        -8.735492041638356E-106,
        2.2127259833925496E-107,
        -5.604900392837224E-109,
        1.419737854999179E-110,
        -3.596237998258763E-112,
        9.109377266078232E-114,
        -2.307432217109123E-115,
        5.844794085299002E-117,
        -1.4805036371705745E-118,
        3.7501595226227194E-120,
        -9.499265041992958E-122,
        2.40619194446752E-123,
        -6.094955397102685E-125,
        1.5438702377042473E-126,
        -3.9106689968592925E-128,
        9.90584028987943E-130,
        -2.5091786578563554E-131,
        6.35582378960246E-133,
        -1.609948973461625E-134,
        4.0780483898724625E-136,
        -1.032981724531519E-137,
        2.6165732752609202E-139,
        -6.627857533408623E-141,
        1.6788559257443675E-142,
        -4.2525917390343004E-144,
        1.0771940713664573E-145,
        -2.728564458083958E-147,
        6.911534513437014E-149,
        -1.7507121442157682E-150,
        4.43460566672392E-152,
        -1.123298737848715E-153,
        2.8453489425693972E-155,
        -7.207353068415137E-157,
        1.8256438595501416E-158,
        -4.624409918974655E-160,
        1.1713767165946985E-161,
        -2.9671318854112526E-163,
        7.515832866319735E-165,
        -1.9037827051837493E-166,
        4.822337927175732E-168,
        -1.221512466761957E-169,
    };

    /**
     * Precomputed factors for {@code k}-th element of the tail function {@code T}.
     * Uses Bernoulli number {@code B_2k} divided by {@code 2k!}.
     * Precomputed for use in test implementations.
     * This is the same as table {@link #F} in 70-digits of precision.
     */
    private static final BigDecimal[] FBD = {
        new BigDecimal("0.08333333333333333333333333333333333333333333333333333333333333333333333"),
        new BigDecimal("-0.001388888888888888888888888888888888888888888888888888888888888888888889"),
        new BigDecimal("0.00003306878306878306878306878306878306878306878306878306878306878306878307"),
        new BigDecimal("-8.267195767195767195767195767195767195767195767195767195767195767195767E-7"),
        new BigDecimal("2.087675698786809897921009032120143231254342365453476564587675698786810E-8"),
        new BigDecimal("-5.284190138687493184847682202179556676911174265671620168974666329163684E-10"),
        new BigDecimal("1.338253653068467883282698097512912327727142541957356772171586986401801E-11"),
        new BigDecimal("-3.389680296322582866830195391249442499572181074411596249961225581103162E-13"),
        new BigDecimal("8.586062056277844564135905450425627133953956127486574969878449381578335E-15"),
        new BigDecimal("-2.174868698558061873041516423865917899851791600154166083524811874481630E-16"),
        new BigDecimal("5.509002828360229515202652608902254877861582704468840789377736849075333E-18"),
        new BigDecimal("-1.395446468581252334070768626406354976391763666911099523783965934267938E-19"),
        new BigDecimal("3.534707039629467471693229977803799214724594564714920359506997731309122E-21"),
        new BigDecimal("-8.953517427037546850402611318112741051627139242784962516444340865535696E-23"),
        new BigDecimal("2.267952452337683060310950738868166063220354329744171261064703326867830E-24"),
        new BigDecimal("-5.744790668872202445263881987607018399624776691789095171764503043537801E-26"),
        new BigDecimal("1.455172475614864901866264867271329335720888955829047351288633402121478E-27"),
        new BigDecimal("-3.685994940665310178181782479908660374446298206435960844182904657554629E-29"),
        new BigDecimal("9.336734257095044672032555152785623295443688712038371425860508861190119E-31"),
        new BigDecimal("-2.365022415700629934559635196369838240069656250349772795125530143735169E-32"),
        new BigDecimal("5.990671762482134304659912396819657826449369990395618132966642413079763E-34"),
        new BigDecimal("-1.517454884468290261710813135864718931540884301245442686973614561814395E-35"),
        new BigDecimal("3.843758125454188232229445290990232105901809047372886539813079625237514E-37"),
        new BigDecimal("-9.736353072646691035267621279250454180955109079541241688773435358308703E-39"),
        new BigDecimal("2.466247044200680957106400280288842885924177338404622199793367088926577E-40"),
        new BigDecimal("-6.247076741820743693148756794723368692576573980221262151470368932374574E-42"),
        new BigDecimal("1.582403024464491429751081706828763940328602762417916616214025303901512E-43"),
        new BigDecimal("-4.008273685948935968530012190521982662681125480849604027743896411659203E-45"),
        new BigDecimal("1.015307585556955631163071394537876232706779463883299635682782384116126E-46"),
        new BigDecimal("-2.571804158241871749924819409764454885573157750221760160818715882306806E-48"),
        new BigDecimal("6.514456035233814931558434858641858023142039648061506239697847672837607E-50"),
        new BigDecimal("-1.650130990689652455506098780479323009187918309124390360514110851564175E-51"),
        new BigDecimal("4.179830628539475894850187234709407032931287099533911224921631428065113E-53"),
        new BigDecimal("-1.058763466770290877027042024279117287335207124617836065073387616228668E-54"),
        new BigDecimal("2.681879191260770666140984858841510339769094268609011851819904574290494E-56"),
        new BigDecimal("-6.793279351107421209527180299533894611894542453231341127791219156100086E-58"),
        new BigDecimal("1.720757761668140490536349940758230664281587517995397800783755191115580E-59"),
        new BigDecimal("-4.358730329348893843400199849773161109127526522657475973184850396137227E-61"),
        new BigDecimal("1.104079290368466675083839597644427323087385806923686190398281791181660E-62"),
        new BigDecimal("-2.796665513378134507204793753118626553864489833892558755670206138679735E-64"),
        new BigDecimal("7.084036501679470198509388422380349334323387828252242164209997075994523E-66"),
        new BigDecimal("-1.794407408289224066605257309336755986704921973905220023359133870266054E-67"),
        new BigDecimal("4.545287063611096107085079124639448185863419826897374715989665643907358E-69"),
        new BigDecimal("-1.151334663198205181273002900786243377460268013686045202405101967894282E-70"),
        new BigDecimal("2.916364771092361354703368980052970742786734157547911896568980746396497E-72"),
        new BigDecimal("-7.387238263497337562573375394709736697786504856753883327773382790549657E-74"),
        new BigDecimal("1.871209311763795306225261871408074659301018846222338710574930531250668E-75"),
        new BigDecimal("-4.739828557761799405499563441210887079197749225080190616793274013578142E-77"),
        new BigDecimal("1.200612599335450651981710022114129123651624711698687507489471047133328E-78"),
        new BigDecimal("-3.041187241514292383037122074838895532798552557535210001089401413468719E-80"),
        new BigDecimal("7.703417274705106272876503394597218882452448065616497738522362835029019E-82"),
        new BigDecimal("-1.951298390909883071112323768145617747486777932628731259552205113296608E-83"),
        new BigDecimal("4.942696565159461474896400153888327970275086487601097361422020921854949E-85"),
        new BigDecimal("-1.251999665917184792168185768825538225661310147841267501859258817882884E-86"),
        new BigDecimal("3.171352201763515460645395167591419654594408306209802797871271530980165E-88"),
        new BigDecimal("-8.033128970735334461394957124140604320908863896357851007376393644320001E-90"),
        new BigDecimal("2.034815339166146570781512075871595570547503242380639808183083362513841E-91"),
        new BigDecimal("-5.154247466447473859069509136779375774820347553341655041460275446975888E-93"),
        new BigDecimal("1.305586135214946724576575477100187893779561015049220316951635323254731E-94"),
        new BigDecimal("-3.307088314175091248451753981253057414970484831126237049698444217345473E-96"),
        new BigDecimal("8.376952560049091303035075843520726698500871006499291574198603410342316E-98"),
        new BigDecimal("-2.121906871749713769528898847038058622493036075204024715103185826773423E-99"),
        new BigDecimal("5.374852895612280256280556992243202193671362471266005683176269739853926E-101"),
        new BigDecimal("-1.361466143217206939250409531337985056551186635590368193154033073280195E-102"),
        new BigDecimal("3.448634027993399034277374049573816904552346268902603942292514314919319E-104"),
        new BigDecimal("-8.735492041638355060271261209502790508674540352967083633115097064950438E-106"),
        new BigDecimal("2.212725983392549708431115456213317404319773840076968700330947158249593E-107"),
        new BigDecimal("-5.604900392837224170822067787299057694158160355283377216951480870287638E-109"),
        new BigDecimal("1.419737854999178767309682770362704493752286624636918355949881058878973E-110"),
        new BigDecimal("-3.596237998258762663674623971191536517120563267758289607457687703620313E-112"),
        new BigDecimal("9.109377266078231864576892767139751023249607479194325282636316738898584E-114"),
        new BigDecimal("-2.307432217109123288503643570464850300232976414806213340886269469255711E-115"),
        new BigDecimal("5.844794085299001994493088929867304932408032086274505089273608956599896E-117"),
        new BigDecimal("-1.480503637170574495251820316298791125081247803550335046176209349324214E-118"),
        new BigDecimal("3.750159522622719689081176129191400562349688962715649262138170984615923E-120"),
        new BigDecimal("-9.499265041992958297390439583396763016764691865952385722782710815110294E-122"),
        new BigDecimal("2.406191944467519874474430124120706183373632626965386180864448667151536E-123"),
        new BigDecimal("-6.094955397102684750831061254616638145129437344495943436935650807455717E-125"),
        new BigDecimal("1.543870237704247145637618175952270849803149674487976961421141600579795E-126"),
        new BigDecimal("-3.910668996859292320146383100735052562051738589560318147853630366021334E-128"),
        new BigDecimal("9.905840289879429767932893840368913666671560408193911745315523946847522E-130"),
        new BigDecimal("-2.509178657856355318831305287294069779076443074810090295827624189594996E-131"),
        new BigDecimal("6.355823789602459805358145464286720693075403061385930768584203812506772E-133"),
        new BigDecimal("-1.609948973461625039730184241507041411509020052499606137340285253441347E-134"),
        new BigDecimal("4.078048389872462246989648408768057411410825453086287743426045724368654E-136"),
        new BigDecimal("-1.032981724531519021447019174458280023312613407565355929241614077244873E-137"),
        new BigDecimal("2.616573275260920172946141886267130378865746840754578100904165069822076E-139"),
        new BigDecimal("-6.627857533408622801054493484333313814259947931062379736028850847212972E-141"),
        new BigDecimal("1.678855925744367305152093934168830190524066196163748280275319889626768E-142"),
        new BigDecimal("-4.252591739034300621563005751491573858481678065504069572450932695353594E-144"),
        new BigDecimal("1.077194071366457292665858859870733628695784553089312112918448661341321E-145"),
        new BigDecimal("-2.728564458083957965649286777541512367443093131510097703167206577666725E-147"),
        new BigDecimal("6.911534513437013691212132922676748830088259405954869110009975085805334E-149"),
        new BigDecimal("-1.750712144215768249498497911921168010135817605446930257283751951348322E-150"),
        new BigDecimal("4.434605666723919586207981310089151331192950428073856854356039822189180E-152"),
        new BigDecimal("-1.123298737848714970168262281651073691524745415149383192677583791635122E-153"),
        new BigDecimal("2.845348942569397093568104834095780921404892435257915257819150653602841E-155"),
        new BigDecimal("-7.207353068415136796682689400677207295096178887722574917666061808587523E-157"),
        new BigDecimal("1.825643859550141758304265123776272180908856385216002502109492295542019E-158"),
        new BigDecimal("-4.624409918974655474068228810977201137320753264948261557312628309361878E-160"),
        new BigDecimal("1.171376716594698503117925402612594894238068184862096636384363155836369E-161"),
        new BigDecimal("-2.967131885411252338073120134667304797306190472043207035461074138316972E-163"),
        new BigDecimal("7.515832866319735281505615656771271060714655242703701767051043339757299E-165"),
        new BigDecimal("-1.903782705183749422163676479489486484370791872044812155268219988500410E-166"),
        new BigDecimal("4.822337927175731599757997875780745381026933501142317572734300292543235E-168"),
        new BigDecimal("-1.221512466761956929673298475247707655443475938093769491269909895545982E-169"),
    };

    /**
     * Precomputed factors for {@code k}-th element of the tail function {@code T}.
     * Uses Bernoulli number {@code B_2k} divided by {@code 2k!}.
     * Precomputed for use in test implementations.
     * This is the same as table {@link #F} in double-double precision.
     */
    private static final DD[] FDD = {
        DD.ofSum(0.08333333333333333, 4.625929269271485E-18),
        DD.ofSum(-0.001388888888888889, 5.300543954373577E-20),
        DD.ofSum(3.306878306878307E-5, -2.2300719288557665E-21),
        DD.ofSum(-8.267195767195768E-7, 3.457597454003665E-23),
        DD.ofSum(2.08767569878681E-8, -1.2073450591132599E-24),
        DD.ofSum(-5.284190138687493E-10, 3.517096671929869E-27),
        DD.ofSum(1.3382536530684679E-11, -2.828354019907999E-29),
        DD.ofSum(-3.3896802963225827E-13, -1.4986928409964295E-29),
        DD.ofSum(8.586062056277845E-15, -6.05252374381974E-31),
        DD.ofSum(-2.174868698558062E-16, 4.961617782549996E-33),
        DD.ofSum(5.5090028283602295E-18, -1.49827152194499E-35),
        DD.ofSum(-1.3954464685812522E-19, -1.0350590497256251E-35),
        DD.ofSum(3.534707039629467E-21, 1.894231142684204E-37),
        DD.ofSum(-8.953517427037546E-23, -5.728752743153026E-39),
        DD.ofSum(2.267952452337683E-24, 1.3043458462619563E-40),
        DD.ofSum(-5.744790668872202E-26, 1.663242973708004E-43),
        DD.ofSum(1.455172475614865E-27, -5.613265715443096E-44),
        DD.ofSum(-3.6859949406653103E-29, 1.0778256413554197E-45),
        DD.ofSum(9.336734257095045E-31, -3.9347970210731877E-47),
        DD.ofSum(-2.36502241570063E-32, 2.0347170931532494E-49),
        DD.ofSum(5.990671762482134E-34, 1.6265467158179092E-50),
        DD.ofSum(-1.5174548844682903E-35, 5.493014407946745E-52),
        DD.ofSum(3.843758125454189E-37, -3.685053096067968E-53),
        DD.ofSum(-9.736353072646691E-39, 2.258059165188444E-55),
        DD.ofSum(2.466247044200681E-40, -1.505641802268162E-56),
        DD.ofSum(-6.247076741820743E-42, -2.7106815859687654E-58),
        DD.ofSum(1.5824030244644914E-43, 2.545428531496969E-60),
        DD.ofSum(-4.008273685948936E-45, -2.2124211668946826E-61),
        DD.ofSum(1.0153075855569557E-46, -9.404269751258486E-63),
        DD.ofSum(-2.5718041582418717E-48, -6.537655454012542E-65),
        DD.ofSum(6.514456035233815E-50, -2.763626172529861E-66),
        DD.ofSum(-1.6501309906896525E-51, 3.1794529475063687E-68),
        DD.ofSum(4.179830628539476E-53, 2.617556823159939E-69),
        DD.ofSum(-1.058763466770291E-54, 6.6915528436035195E-71),
        DD.ofSum(2.6818791912607708E-56, -8.70695425146146E-73),
        DD.ofSum(-6.793279351107421E-58, 2.795667911354165E-74),
        DD.ofSum(1.7207577616681404E-59, 4.65433497191727E-76),
        DD.ofSum(-4.358730329348894E-61, 2.8840522874209336E-77),
        DD.ofSum(1.1040792903684666E-62, 6.624841731022409E-79),
        DD.ofSum(-2.7966655133781345E-64, 2.628041826403209E-81),
        DD.ofSum(7.084036501679471E-66, -5.026235239023924E-82),
        DD.ofSum(-1.794407408289224E-67, 1.5372719769275798E-84),
        DD.ofSum(4.545287063611096E-69, 9.87696151726261E-87),
        DD.ofSum(-1.1513346631982051E-70, -7.192856523313341E-87),
        DD.ofSum(2.9163647710923614E-72, -3.8911087510195904E-89),
        DD.ofSum(-7.387238263497337E-74, -6.923136687699924E-90),
        DD.ofSum(1.8712093117637953E-75, 1.5886680102062367E-92),
        DD.ofSum(-4.739828557761799E-77, -9.517121002177184E-94),
        DD.ofSum(1.2006125993354507E-78, -1.109850335891779E-95),
        DD.ofSum(-3.0411872415142924E-80, 5.125117133572647E-97),
        DD.ofSum(7.703417274705106E-82, 3.948211996024456E-99),
        DD.ofSum(-1.951298390909883E-83, -1.2533409416284754E-99),
        DD.ofSum(4.942696565159462E-85, -2.8094990080509668E-101),
        DD.ofSum(-1.2519996659171848E-86, -2.5859037541718075E-103),
        DD.ofSum(3.1713522017635153E-88, 1.808466797142321E-104),
        DD.ofSum(-8.033128970735334E-90, -5.501602254025203E-106),
        DD.ofSum(2.0348153391661465E-91, 4.956249311149982E-108),
        DD.ofSum(-5.154247466447474E-93, -2.4639060810936437E-109),
        DD.ofSum(1.3055861352149468E-94, -3.669056422783558E-111),
        DD.ofSum(-3.307088314175091E-96, -6.886640190175871E-113),
        DD.ofSum(8.376952560049092E-98, -6.082546927852001E-114),
        DD.ofSum(-2.1219068717497136E-99, -1.893178093634648E-115),
        DD.ofSum(5.37485289561228E-101, 1.5431494060360965E-118),
        DD.ofSum(-1.3614661432172069E-102, -4.0565948103494285E-119),
        DD.ofSum(3.448634027993399E-104, 2.9458047085233967E-120),
        DD.ofSum(-8.735492041638356E-106, 9.4189357054137E-122),
        DD.ofSum(2.2127259833925496E-107, 1.2061839538632616E-123),
        DD.ofSum(-5.604900392837224E-109, 1.1590480702591175E-125),
        DD.ofSum(1.419737854999179E-110, -1.0538661729107658E-126),
        DD.ofSum(-3.596237998258763E-112, 1.3118059698383575E-128),
        DD.ofSum(9.109377266078232E-114, -5.075775794901921E-131),
        DD.ofSum(-2.307432217109123E-115, -1.0179374029871243E-131),
        DD.ofSum(5.844794085299002E-117, 3.158983160261219E-133),
        DD.ofSum(-1.4805036371705745E-118, -1.8032521549667245E-135),
        DD.ofSum(3.7501595226227194E-120, 2.8585141457797E-136),
        DD.ofSum(-9.499265041992958E-122, -2.9137013725177297E-139),
        DD.ofSum(2.40619194446752E-123, -2.156821690478659E-140),
        DD.ofSum(-6.094955397102685E-125, -2.4131212075875234E-141),
        DD.ofSum(1.5438702377042473E-126, -1.4827854235963976E-142),
        DD.ofSum(-3.9106689968592925E-128, 1.9958189536928135E-144),
        DD.ofSum(9.90584028987943E-130, -5.990937108052624E-146),
        DD.ofSum(-2.5091786578563554E-131, 1.280123839457573E-147),
        DD.ofSum(6.35582378960246E-133, -3.3994016155804947E-149),
        DD.ofSum(-1.609948973461625E-134, 1.1085599508572997E-151),
        DD.ofSum(4.0780483898724625E-136, -2.2687099531588687E-152),
        DD.ofSum(-1.032981724531519E-137, -9.220601136512268E-155),
        DD.ofSum(2.6165732752609202E-139, -4.3351815619058493E-156),
        DD.ofSum(-6.627857533408623E-141, 5.518180594483479E-157),
        DD.ofSum(1.6788559257443675E-142, -1.7064658138350165E-158),
        DD.ofSum(-4.2525917390343004E-144, -2.3021245512754632E-160),
        DD.ofSum(1.0771940713664573E-145, -2.977662208872027E-162),
        DD.ofSum(-2.728564458083958E-147, 7.87584867255881E-164),
        DD.ofSum(6.911534513437014E-149, 2.3434612729446457E-166),
        DD.ofSum(-1.7507121442157682E-150, -3.610113360795167E-167),
        DD.ofSum(4.43460566672392E-152, -9.633244302445706E-169),
        DD.ofSum(-1.123298737848715E-153, 6.407992585647102E-170),
        DD.ofSum(2.8453489425693972E-155, -1.261702070020168E-171),
        DD.ofSum(-7.207353068415137E-157, 1.8745992502888998E-173),
        DD.ofSum(1.8256438595501416E-158, 1.1410294135768043E-174),
        DD.ofSum(-4.624409918974655E-160, -2.6688757360284575E-176),
        DD.ofSum(1.1713767165946985E-161, 5.7933128244158574E-179),
        DD.ofSum(-2.9671318854112526E-163, 2.6093750293274783E-179),
        DD.ofSum(7.515832866319735E-165, 5.996609111087652E-182),
        DD.ofSum(-1.9037827051837493E-166, -1.0499629634577001E-182),
        DD.ofSum(4.822337927175732E-168, -4.3170232110295926E-184),
        DD.ofSum(-1.221512466761957E-169, 2.050787849799304E-186),
    };

    /**
     * Compute the power function {@code (x+n)^s} in double precision.
     */
    @FunctionalInterface
    interface PowOperator {
        /**
         * Compute number {@code x+n} raised to the power {@code s}.
         *
         * @param x Number.
         * @param n Number.
         * @param s Power.
         * @return result
         */
        double apply(double x, int n, double s);
    }

    /**
     * Compute the power function {@code x^n} in double-double precision.
     */
    @FunctionalInterface
    interface ScaledPowOperator {
        /**
         * Compute number {@code x} raised to the power {@code n}.
         *
         * <p>The value is returned as fractional {@code f} and integral
         * {@code 2^exp} components.
         * <pre>
         * (x+xx)^n = (f+ff) * 2^exp
         * </pre>
         *
         * @param x Number.
         * @param n Power.
         * @param exp Result power of two scale factor (integral exponent).
         * @return Fraction part.
         * @see DD#frexp(int[])
         */
        DD apply(DD x, int n, long[] exp);
    }

    /** Context for the zeta implementation.
     * This is used to control how the test zeta implementation is computed.
     * Contains options for double, double-double and BigDecimal implementations. */
    private static final class Context {
        // Options flags may not be supported by all implementations

        /** Use extended precision power in the main power terms. */
        static final int EXT_POW_TERMS = 1;
        /** Use extended precision power in a series summation of power terms. */
        static final int EXT_POW_SERIES = 2;

        /** Use extended precision summation. */
        static final int EXT_SUM = 4;

        /** Return the result scaled by 2^106. This is the scale used for the
         * tail scaling option. This is only applied when tail scaling is enabled. */
        static final int SCALED_RESULT = 8;

        /** Use the power function to compute the power term in the tail series. */
        static final int TAIL_POW = 16;

        /** Use accurate add for the main terms in the DD implementation. */
        static final int AA_TERMS = 64;
        /** Use accurate add for the series summation in the DD implementation. */
        static final int AA_SERIES = 128;

        /** Option to use scaling in the tail series to prevent underflow. */
        static final int TAIL_SCALING = 256;

        /** Option to support summation of sub-normal terms. */
        static final int SUB_NORMAL_SUM = 512;

        /** Option to switch the series power from the extended precision power
         * ({@link #EXT_POW_SERIES}) to the standard power when the remaining terms
         * are too small for its error to change the result (DD implementation). */
        static final int POW_SWITCH = 1024;

        // Default contexts optimised using the precision tests

        /** Context for double precision zeta implementation. */
        static final Context DOUBLE = Context.of(9, 15);
        /** Context for double precision zeta implementation for a reference
         * implementation where tail divergence will never occur.
         * The N and M are chosen using the test fixture
         * {@code testTailConvergenceLimit}.
         * Could use (50, 53) but this will be ~8% faster by using fewer
         * power operations. */
        static final Context DOUBLE_REF = Context.of(46, 39);

        /** Context for double precision using the DD zeta implementation.
         * Uses standard DD pow for all terms. Converge the tail beyond 53-bits. */
        static final Context DD_DOUBLE = Context.of(9, 15)
            .withEpsilon(0x1p-58).withOptions(1);
        /** Context for double-double precision using the DD zeta implementation.
         * Uses DDMath for the most important terms and for the series terms until the
         * remaining terms are too small for the DD pow error to change the result
         * ({@link #POW_SWITCH}). Accurate add does not improve the error.
         *
         * <p>N and M from the tail convergence model ({@code testTailConvergenceModel}) on the
         * integer s domain between the 2^108 and 2^-1075 contours at 2^-109: M=40 requires
         * N=12 (n=11.82); M=30 requires N=13 (n=12.07). Confirmed on the integer s data
         * ({@code testPrecisonDD}): no forced exits from N=12 with M=40.
         *
         * <p>The forward terms are the main error source: with DD pow (error ~2s eps) for all
         * series terms the max error on the integer s data is 11 eps (M=40; 23 eps with M=30).
         * The power switch reduces this to 2 eps at a small cost. The tail terms are derived
         * from the series power and their error is not significant. */
        static final Context DD_DOUBLE_DOUBLE = Context.of(12, 40)
            .withEpsilon(0x1p-109).withOptions(EXT_POW_TERMS | EXT_POW_SERIES | POW_SWITCH);

        // BigDecimal implementation is very robust to different N.
        // Here N ~ M on the test data with precision +1 digit than the expected 17 per double.

        // TODO - re-optimise. Requires better test data

        // The tail stops at a term below epsilon relative to the sum. The BigDecimal
        // contexts are used as references more accurate than the target precision:
        // epsilon is 7-10 bits beyond the target (double 53 + 7; double-double 106 + 10;
        // quad-double 212 + 10). The tests require this: e.g. T_BD_ZETA_2_POW_N1075
        // (0.002 ulp at 106 bits) fails at 2^-113; BD_DOUBLE fails at 2^-56.

        /** Context for double precision using the BigDecimal zeta implementation. */
        static final Context BD_DOUBLE = Context.of(9, 15).withMathContext(new MathContext(18))
            .withEpsilon(0x1p-60);
        /** Context for double-double precision using the BigDecimal zeta implementation. */
        static final Context BD_DOUBLE_DOUBLE = Context.of(13, 40).withMathContext(new MathContext(36))
            .withEpsilon(0x1p-116);
        /** Context for quad-double precision using the BigDecimal zeta implementation. */
        static final Context BD_QUAD_DOUBLE = Context.of(37, 50).withMathContext(new MathContext(70))
            .withEpsilon(0x1p-222);
        /** Context of {@link HurwitzZetaTest#zetaNegativeRoot(int, double)} for a result with
         * cancellation (odd s). */
        static final Context ROOT = BD_DOUBLE_DOUBLE;
        /** Context of {@link HurwitzZetaTest#zetaNegativeRoot(int, double)} for a result without
         * cancellation (even s; odd s at a half-integer). */
        static final Context ROOT_NO_CANCELLATION = BD_DOUBLE;

        /** Default epsilon for the series summations. */
        private static final double EPS = 0x1p-56;
        /** Default math context for extended precision BigDecimal implementation. */
        private static final MathContext MC = MathContext.DECIMAL128;
        /** Default options. Configured for the double implementation:
         * use extended precision pow everywhere; extended precision sum;
         * tail scaling to reduce underflow; and support sub-normal summation. */
        private static final int DEFAULT_OPTIONS = EXT_POW_TERMS | EXT_POW_SERIES | EXT_SUM | TAIL_SCALING | SUB_NORMAL_SUM;

        /** N. */
        private final int n;
        /** M. */
        private final int m;
        /** Epsilon for convergence of series summations. */
        private final double eps;
        /** Math context for extended precision evaluations. */
        private final MathContext mc;
        /** Options flags. */
        private final int options;

        /**
         * Create an instance.
         *
         * @param n the number of terms for the series sum
         * @param m the number of terms for the tail sum
         * @param eps the epsilon for series summations
         * @param mc the math context for BigDecimal evaluations
         * @param options the options
         */
        private Context(int n, int m, double eps, MathContext mc,
            int options) {
            // Assume all tables for the tail series are the same size
            if (m > RF.length) {
                throw new IllegalArgumentException("Unsupported M: " + m);
            }
            this.n = n;
            this.m = m;
            this.eps = eps;
            this.mc = mc;
            this.options = options;
        }

        /**
         * Create a context.
         *
         * @param n the number of terms N.
         * @param m the number of terms M.
         * @return the context
         */
        static Context of(int n, int m) {
            return new Context(n, m, EPS, MC, DEFAULT_OPTIONS);
        }

        /**
         * Return a context that uses the provided number of terms N.
         *
         * @param value the value
         * @return the context
         */
        Context withN(int value) {
            return new Context(value, m, eps, mc, options);
        }

        /**
         * Return a context that uses the provided convergence epsilon in summations.
         *
         * @param value the value
         * @return the context
         */
        Context withEpsilon(double value) {
            return new Context(n, m, value, mc, options);
        }

        /**
         * Return a context that uses the provided MathContext.
         *
         * @param value the value
         * @return the context
         */
        Context withMathContext(MathContext value) {
            return new Context(n, m, eps, value, options);
        }

        /**
         * Return a context that uses the provided options.
         *
         * @param value the value
         * @return the context
         */
        Context withOptions(int value) {
            return new Context(n, m, eps, mc, value);
        }

        /**
         * Return a context that adds the provided options to the current options.
         *
         * @param value the value
         * @return the context
         */
        Context addOptions(int value) {
            return new Context(n, m, eps, mc, options | value);
        }

        /**
         * Gets N.
         * @return n
         */
        int getN() {
            return n;
        }

        /**
         * Gets M.
         * @return m
         */
        int getM() {
            return m;
        }

        /**
         * Gets the convergence epsilon for series summations.
         * @return the epsilon
         */
        double getEps() {
            return eps;
        }

        /**
         * Gets the math context for extended precision evaluations.
         * @return the math context
         */
        MathContext getMathContext() {
            return mc;
        }

        /**
         * Checks if the option is set. All bits in the option must be enabled
         * in the configured options.
         *
         * @param option the option
         * @return true if all the option bits are enabled
         */
        boolean isSet(int option) {
            return (options & option) == option;
        }

        /**
         * Extended precision power function {@code (x+y)^z}.
         *
         * <p>Warning: assumes x+y is finite; z is negative and finite.
         * This method is used for testing where the arguments should be {@code x + n}
         * with x finite and less than 2^53; and n a small integer.
         *
         * @param x the argument x ({@code < 2^53})
         * @param y the argument y
         * @param z the exponent z ({@code < 0})
         * @return the result
         */
        static double extPow(double x, int y, double z) {
            // Use a test function with support for (a+n) > 0.
            // This must handle possible overflow when (a+n) < 1 and z is -large.
            return PowXPNTest.powxpn(x, y, z);
        }

        /**
         * Extended precision power function {@code (x+n)^z} for the zeta series terms
         * when {@code a > 0}. Mirrors {@link HurwitzZeta#extPowxpn(double, int, double)}.
         *
         * <p>The domain is limited by the single-term trap for large {@code s}
         * ({@link #SINGLE_TERM_S}): the exponent is {@code -s}, {@code 1-s}, or half of
         * these for a scaled power, so {@code |z| < 350}. For the wider domain
         * including {@code x + n < 1} see {@link #extPow(double, int, double)}.
         *
         * @param x the argument x ({@code 0 < x < 2^53})
         * @param n the argument n ({@code >= 1})
         * @param z the exponent z ({@code -350 < z < 0})
         * @return the result
         */
        static double extPowxpn(double x, int n, double z) {
            // (s+ss)^z = s^z * (1+t)^z with t = ss/s and |t| <= 2^-53.
            // Taylor series: (1+t)^z - 1 = zt + z(z-1)t^2/2! + ...
            // For |z| < 350 the second term is below (350 * 2^-53)^2 / 2 < 2^-90 relative
            // to the result and is ignored. The sign of ss is not changed: the
            // correction can be in either direction.
            final DD d = DD.ofSum(x, n);
            final double s = d.hi();
            final double ss = d.lo();
            final double r = Math.pow(s, z);
            return r + r * (z * ss / s);
        }

        /**
         * Standard precision {@code (x+y)^z}.
         *
         * @param x the argument x.
         * @param y the argument y.
         * @param z the exponent z.
         * @return the result
         */
        static double stdPow(double x, int y, double z) {
            return Math.pow(x + y, z);
        }
    }

    /**
     * Compute the sum of {@code (x, xx)} and {@code (y, yy)}.
     *
     * <p><strong>*** This code has been extracted from the DD class for testing***</strong>.
     *
     * <p>It is not part of the public API. The method has been adapted to use
     * DD arguments and DD.ofSum for all twoSum and fastTwoSum operations. This makes it
     * slower than an optimal implementation that has access to the private DD constructor
     * (and fastTwoSum to compute the round-off).
     *
     * <p>The high-part of the result is within 1 ulp of the true sum {@code e}. The
     * low-part of the result is within 1 ulp of the result of the high-part subtracted
     * from the true sum {@code e - hi}.
     *
     * <p>Note: This is an internal helper method used when accuracy is required. The
     * computed result is within 1 eps of the exact result where eps is 2<sup>-106</sup>.
     * The performance is approximately 2-fold slower than {@link DD#add(DD)} (perhaps
     * more given the lack of fastTwoSum).
     *
     * @param x (x, xx).
     * @param y (y, yy).
     * @return the sum
     */
    private static DD accurateAdd(DD x, DD y) {
        // Expansion sum (Schewchuk Fig 7): (x, xx) + (x, yy) -> (s0, s1, s2, s3)
        DD s = DD.ofSum(x.lo(), y.lo());
        double s3 = s.lo();
        s = DD.ofSum(x.hi(), s.hi());
        // (s0, s1, s2) == (s.hi(), s.lo(), s3)
        double s0 = s.hi();
        s = DD.ofSum(s.lo(), y.hi());
        double s2 = s.lo();
        s = DD.ofSum(s0, s.hi());
        // s1 = s.lo()
        s0 = s.hi();
        // Compress (Schewchuk Fig. 15) (s0, s1, s2, s3) -> (s0, s1)
        // fastTwoSum
        s = DD.ofSum(s.lo(), s2);
        final double s1 = s.hi();
        // fastTwoSum
        s = DD.ofSum(s.lo(), s3);
        // s2 = s.hi()
        s3 = s.lo();
        // fastTwoSum
        s = DD.ofSum(s1, s.hi());
        s2 = s.lo();
        // fastTwoSum
        s = DD.ofSum(s0, s.hi());
        // Here (s0, s1) = s
        // e = exact 212-bit result
        // |e - s0| <= ulp(s0)
        // |s1 + s2 + s3| <= ulp(e - s0)   (Sum magnitudes small to high)
        // fastTwoSum
        return DD.ofSum(s.hi(), s3 + s2 + s.lo());
    }

    /** Define the expected error for a test. */
    private interface TestError {
        /**
         * @return maximum allowed error
         */
        double getTolerance();

        /**
         * @return maximum allowed RMS error
         */
        double getRmsTolerance();
    }

    /** Define a test for an extended precision zeta function.
     * Results are computed as BigDecimal. Errors are reported using the
     * scaled relative error 2^b * (actual - expected) / expected. */
    private interface ExtendedPrecisionTestCase extends TestError {
        /**
         * @return function to test
         */
        BiFunction<Integer, Double, BigDecimal> getFunction();

        /**
         * @return Filenames of the test data
         */
        String[] getFilenames();

        /**
         * Get the scale for the relative error. Use 52 for the approximate equivalent
         * of 1 ULP in double precision; 105 for double-double precision.
         * Note that arbitrary precision computation using BigDecimal does
         * not have an equivalent to a ULP as the mantissa is not fixed. Scaling
         * the relative error is for convenience.
         *
         * @return Scale to apply to the relative error.
         * @see Math#scalb(double, int)
         */
        int scale();
    }

    /** Define a test for a double precision zeta function. */
    private interface DoublePrecisionTestCase extends TestError {
        /**
         * @return function to test
         */
        DoubleBinaryOperator getFunction();

        /**
         * @return Filenames of the test data
         */
        String[] getFilenames();
    }

    /**
     * Define the test cases for the zeta function.
     * This encapsulates the function to test, the expected maximum and RMS error, and
     * the resource file(s) containing the data.
     */
    private enum ZetaTestCase implements DoublePrecisionTestCase {
        // Prefix T_ for test code in this class.
        // Note: Testing code may skip tests so here the RMS tolerance is configured
        // to be more lenient. It may approach the max depending on the included cases.

        // Testing implementations for negative a.
        // Requires accurate evaluation with integer s (IS).

        // The double implementation is accurate until zeta values are sub-normal
        T_DOUBLE_ZETA_IS((s, a) -> HurwitzZetaTest.zeta(s, a, Context.DOUBLE), INT_TEST_RESOURCES, 1.5, 0.75),
        // Standard double precision sum and power function works
        // with sub-normal term scaling
        T_ZETA_2_POW_N1022_STD((s, a) -> HurwitzZetaTest.zeta(s, a,
            Context.DOUBLE.withOptions(Context.SUB_NORMAL_SUM + Context.TAIL_SCALING)
        ), "hzeta_2p-1022.csv", 50, 1.5),
        T_ZETA_DOMAIN_2_POW_N1022_STD((s, a) -> HurwitzZetaTest.zeta(s, a,
            Context.DOUBLE.withOptions(Context.SUB_NORMAL_SUM + Context.TAIL_SCALING)
        ), "hzeta_domain_2p-1022.csv", 65, 0.95),
        // These are within 0.5 ULP as a double-double but rounding put single errors at just over 0.5 ulp.
        // The zeta values are far below the min double value.
        T_BD_ZETA_IS((s, a) -> HurwitzZetaTest.zeta((int) s, new BigDecimal(a), null, Context.BD_DOUBLE).doubleValue(),
            EXT_INT_TEST_RESOURCES, 0.56, 0.2),
        T_DD_ZETA_IS((s, a) -> {
            final int[] exp = {0};
            final DD r = HurwitzZetaTest.zeta((int) s, DD.of(a), null, exp, Context.DD_DOUBLE);
            return Math.scalb(r.hi(), exp[0]);
        }, EXT_INT_TEST_RESOURCES, 0.52, 0.2),

        // No cancellation - all implementations work
        T_DOUBLE_ZETA_S2_4_N_A1_15((s, a) -> HurwitzZetaTest.zetaNegative((int) s, a, false), "hzeta_s2_4_na1_15_p0.5_p0x1p-1.csv", 1.5, 0.75),
        T_DOUBLE_ZETA_S2_4_N_A40_99((s, a) -> HurwitzZetaTest.zetaNegative((int) s, a, false), "hzeta_s2_4_na40_99_p0.5_p0x1p-1.csv", 2.0, 0.75),
        // These use a context to evaluate to double precision
        T_BD_ZETA_S2_4_N_A1_15((s, a) -> HurwitzZetaTest.zetaNegativeBD((int) s, a), "hzeta_s2_4_na1_15_p0.5_p0x1p-1.csv", 0.57, 0.2),
        T_BD_ZETA_S2_4_N_A40_99((s, a) -> HurwitzZetaTest.zetaNegativeBD((int) s, a), "hzeta_s2_4_na40_99_p0.5_p0x1p-1.csv", 0.57, 0.2),
        T_DD_ZETA_S2_4_N_A1_15((s, a) -> HurwitzZetaTest.zetaNegativeDD((int) s, a), "hzeta_s2_4_na1_15_p0.5_p0x1p-1.csv", 0.57, 0.2),
        T_DD_ZETA_S2_4_N_A40_99((s, a) -> HurwitzZetaTest.zetaNegativeDD((int) s, a), "hzeta_s2_4_na40_99_p0.5_p0x1p-1.csv", 0.57, 0.2),

        // Double arithmetic is max error ~24-bits when cancellation is expected
        // Note: Testing code may skip tests so here the RMS is configured to the same as the max
        T_DOUBLE_ZETA_S3_5_N_A1_15_HALF_B30((s, a) -> HurwitzZetaTest.zetaNegative((int) s, a, false), "hzeta_s3_5_na1_15_p0.5_p0x1p-30.csv", 0x1p24, 0x1p24),
        // Computing the largest terms in extended precision error improves 6 bits
        T_DOUBLE_P_ZETA_S3_5_N_A1_15_HALF_B30((s, a) -> HurwitzZetaTest.zetaNegative((int) s, a, true), "hzeta_s3_5_na1_15_p0.5_p0x1p-30.csv", 0x1p17, 0x1p17),

        // Extended precision implementations
        T_BD_ZETA_S3_5_N_A1_15_HALF_B30((s, a) -> HurwitzZetaTest.zetaNegativeBD((int) s, a), "hzeta_s3_5_na40_99_p0.5_p0x1p-30.csv", 0, 0),
        T_BD_ZETA_S3_5_N_A40_99_HALF_B30((s, a) -> HurwitzZetaTest.zetaNegativeBD((int) s, a), "hzeta_s3_5_na40_99_p0.5_p0x1p-30.csv", 0, 0),
        T_DD_ZETA_S3_5_N_A1_15_HALF_B30((s, a) -> HurwitzZetaTest.zetaNegativeDD((int) s, a), "hzeta_s3_5_na40_99_p0.5_p0x1p-30.csv", 0, 0),
        T_DD_ZETA_S3_5_N_A40_99_HALF_B30((s, a) -> HurwitzZetaTest.zetaNegativeDD((int) s, a), "hzeta_s3_5_na40_99_p0.5_p0x1p-30.csv", 0, 0),

        // Roots are the point of maximum cancellation
        // Double arithmetic has only a few bits of precision on average; and may have no bits correct
        T_DOUBLE_ZETA_ROOT_S3_21_N_A0_100((s, a) -> HurwitzZetaTest.zetaNegative((int) s, a, false), "hzeta_root_s3_21_na2b0_2b6.csv", 0x1p55, 0x1p52),
        // Computing the largest terms in extended precision allows a few bits of precision
        T_DOUBLE_P_ZETA_ROOT_S3_21_N_A0_100((s, a) -> HurwitzZetaTest.zetaNegative((int) s, a, true), "hzeta_root_s3_21_na2b0_2b6.csv", 0x1p48, 0x1p45),

        // The function used to locate roots (zetaNegativeRoot) must be correctly rounded near a root
        // (odd s). Even s is not used by the root finders (the context is not correctly rounded).
        T_BD_ZETA_DOMAIN_NA_ROOTS((s, a) -> HurwitzZetaTest.zetaNegativeRoot((int) s, a), DOMAIN_NA_ROOTS_RESOURCES, 0, 0),
        T_BD_ZETA_DOMAIN_NA_CANCELLATION_ODD((s, a) -> HurwitzZetaTest.zetaNegativeRoot((int) s, a),
            DOMAIN_NA_CANCELLATION_ODD_RESOURCES, 0, 0),
        // Closest approach to a half-integer (largest cancellation for each odd s); the even s
        // rows are also correctly rounded
        T_BD_ZETA_DOMAIN_NA_HALF_NEIGHBOUR((s, a) -> HurwitzZetaTest.zetaNegativeRoot((int) s, a),
            "hzeta_negs_halfnb_s2_1067.csv", 0, 0),
        // 1 ULP on the case of total cancellation: 3.0, -2.4994443912584825
        T_DD_ZETA_DOMAIN_NA_ROOTS((s, a) -> HurwitzZetaTest.zetaNegativeDD((int) s, a), DOMAIN_NA_ROOTS_RESOURCES, 0.7, 0.7),

        // Final implementation
        ZETA_S1_4_A1_8(HurwitzZeta::value, "hzeta_s1_4_a1_8.csv", 1.5, 0.3),
        ZETA_S1_4_A8_32(HurwitzZeta::value, "hzeta_s1_4_a8_32.csv", 2, 0.49),
        ZETA_S1_4_A32_2147483648(HurwitzZeta::value, "hzeta_s1_4_a32_2147483648.csv", 1.8, 0.5),
        ZETA_S1_4_A0_1(HurwitzZeta::value, "hzeta_s1_4_a0_1.csv", 1.5, 0.35),
        ZETA_S1_4_A0(HurwitzZeta::value, "hzeta_s1_4_a1e-16_1e-14.csv", 1.25, 0.22),
        ZETA_S4_32_A1_8(HurwitzZeta::value, "hzeta_s4_32_a1_8.csv", 1.3, 0.4),
        ZETA_S1_19_A2147483648_1E16(HurwitzZeta::value, "hzeta_s1_19_a2147483648_10000000000000000.csv", 1.8, 0.5),
        // Data that tests the convergence of the tail series with large s and s ~ (a+N).
        // Most of the results are sub-normal. The final implementation should compute zero
        // and not create +/-infinity from overflow of the tail series Pochammer term.
        ZETA_CONVERGENCE(HurwitzZeta::value, EXT_INT_TEST_RESOURCES, 3, 0.25),
        // TODO: These may not be very useful.
        // We require a set of data where a^-s is normal and (a+1)^-s is sub-normal
        // Terms of the series (a+k)^-s are sub-normal
        // 1.33% of results are sub-normal
        ZETA_S20_1024_AP9_SUB_NORMAL_1023(HurwitzZeta::value, "hzeta_s20_1024_ap9_subnormal1023.csv", 1.95, 0.3),
        // 38.4% of results are sub-normal
        ZETA_S20_1024_AP1_SUB_NORMAL_1040(HurwitzZeta::value, "hzeta_s20_1024_ap1_subnormal1040.csv", 1.55, 0.2),
        // 48.3% of results are sub-normal
        ZETA_S20_1024_AP1_SUB_NORMAL_1053(HurwitzZeta::value, "hzeta_s20_1024_ap1_subnormal1053.csv", 1.2, 0.15),
        // 100% of results are sub-normal
        // Max: asymptotic route with a sub-normal result (s=20.24, a=9.13e15)
        ZETA_S20_1024_AP0_1_SUB_NORMAL_1073(HurwitzZeta::value, "hzeta_s20_1024_ap0.1_subnormal1073.csv", 0.8, 0.1),
        // Full domain range that evaluates at 2^-1022 and 2^-1065
        ZETA_2_POW_N1022(HurwitzZeta::value, "hzeta_2p-1022.csv", -1.35, 0.35),
        ZETA_2_POW_N1065(HurwitzZeta::value, "hzeta_2p-1065.csv", 0.6, 0.1),
        ZETA_2_POW_N1075(HurwitzZeta::value, "hzeta_2p-1075.csv", 0.6, 0.1),
        // Overflow contour for a < 1 (zeta = a^-s): finite and infinite results either side
        // of the overflow threshold (errors at the margin measured with infinity as 2^1024)
        ZETA_2_POW_1024(HurwitzZeta::value, "hzeta_2p1024.csv", 1.5, 0.25),
        // Sub-normal contours
        ZETA_SUB_NORMAL(HurwitzZeta::value, SUB_NORMAL_RESOURCES, 2.0, 0.5),
        // Random samples from the domain
        ZETA_DOMAIN(HurwitzZeta::value, DOMAIN_RESOURCES, 2.0, 0.5),
        // Random samples from the domain a < 1 (measured max 1.37, RMS 0.318)
        ZETA_DOMAIN_A01(HurwitzZeta::value, DOMAIN_A01_RESOURCES, 1.5, 0.35),
        // Negative a. Note: s = 2 is computed using Trigamma (max ~0.95 ulp; s = 4 is ~0.5 ulp).
        ZETA_S2_4_N_A1_15(HurwitzZeta::value, "hzeta_s2_4_na1_15_p0.5_p0x1p-1.csv", 1.0, 0.2),
        ZETA_S2_4_N_A40_99(HurwitzZeta::value, "hzeta_s2_4_na40_99_p0.5_p0x1p-1.csv", 1.0, 0.2),
        ZETA_S2_4_N_A1_15_B30(HurwitzZeta::value, "hzeta_s2_4_na1_15_p0x1p-30.csv", 0.55, 0.02),
        ZETA_S2_4_N_A1_15_HALF_B30(HurwitzZeta::value, "hzeta_s2_4_na1_15_p0.5_p0x1p-30.csv", 0.8, 0.2),
        ZETA_S3_5_N_A1_15(HurwitzZeta::value, "hzeta_s3_5_na1_15_p0.5_p0x1p-1.csv", 0.6, 0.07),
        ZETA_S3_5_N_A40_99(HurwitzZeta::value, "hzeta_s3_5_na40_99_p0.5_p0x1p-1.csv", 0.6, 0.11),
        ZETA_S3_5_N_A1_15_B30(HurwitzZeta::value, "hzeta_s3_5_na1_15_p0x1p-30.csv", 0, 0),
        ZETA_S3_5_N_A1_15_HALF_B30(HurwitzZeta::value, "hzeta_s3_5_na1_15_p0.5_p0x1p-30.csv", 0, 0),
        ZETA_S3_5_N_A40_99_HALF_B30(HurwitzZeta::value, "hzeta_s3_5_na40_99_p0.5_p0x1p-30.csv", 0.7, 0.08),
        ZETA_S6_50_N_A400_999_HALF_B3(HurwitzZeta::value, "hzeta_s6_50_na400_999_p0.5_p0x1p-3.csv", 0.52, 0.1),
        ZETA_S7_51_N_A400_999_HALF_B3(HurwitzZeta::value, "hzeta_s7_51_na400_999_p0.5_p0x1p-3.csv", 0.6, 0.06),
        // Random samples from the domain a < 0 where the result is finite (measured max 0.873,
        // RMS 0.034; the max is s = 2 (Trigamma), other s max 0.525)
        ZETA_DOMAIN_NA(HurwitzZeta::value, DOMAIN_NA_RESOURCES, 1.25, 0.05),
        // Random samples with a spread of cancellation (odd s) or rho (even s) (measured max 0.883,
        // RMS 0.044; the max is s = 2 (Trigamma), other s max 0.515)
        ZETA_DOMAIN_NA_CANCELLATION(HurwitzZeta::value, DOMAIN_NA_CANCELLATION_RESOURCES, 1.0, 0.075),
        // Special points: overflow edge; exact half-integers with sub-normal and zero results
        // (measured max 0.745, RMS 0.031; the max is a sub-normal result)
        ZETA_DOMAIN_NA_SPECIAL(HurwitzZeta::value, DOMAIN_NA_SPECIAL_RESOURCES, 1.3, 0.2),
        // Roots: the point of maximum cancellation
        ZETA_DOMAIN_NA_ROOTS(HurwitzZeta::value, DOMAIN_NA_ROOTS_RESOURCES, 0.9, 0.09);

//        JDK Temurin 25.492-b09
//        T_DOUBLE_ZETA_IS                         max        1.05975   RMS       0.260675   mean    -0.00757331  n  6000  (392ms)
//        T_ZETA_2_POW_N1022_STD                   max        44.7747   RMS        1.32645   mean      0.0340032  n  1999  (13.6ms)
//        T_ZETA_DOMAIN_2_POW_N1022_STD            max        58.8128   RMS       0.883161   mean    -0.00500754  n 50000  (714ms)
//        T_BD_ZETA_IS                             max       0.552489   RMS      0.0369241   mean    0.000364038  n 16836  (1.33e+03ms)
//        T_DD_ZETA_IS                             max       0.509511   RMS      0.0149965   mean   -2.98738e-05  n 16836  (328ms)
//        T_DOUBLE_ZETA_S2_4_N_A1_15               max        1.43054   RMS       0.363239   mean    -0.00657329  n  3000  (59.0ms)
//        T_DOUBLE_ZETA_S2_4_N_A40_99              max        1.40007   RMS       0.398324   mean    -0.00538358  n  3000  (81.8ms)
//        T_BD_ZETA_S2_4_N_A1_15                   max       0.550507   RMS      0.0510756   mean    0.000694938  n  3000  (171ms)
//        T_BD_ZETA_S2_4_N_A40_99                  max       0.566598   RMS      0.0524151   mean   -0.000150341  n  3000  (285ms)
//        T_DD_ZETA_S2_4_N_A1_15                   max       0.504587   RMS      0.0159107   mean   -0.000503140  n  3000  (49.7ms)
//        T_DD_ZETA_S2_4_N_A40_99                  max       0.507904   RMS      0.0260235   mean   -0.000670253  n  3000  (69.6ms)
//        T_DOUBLE_ZETA_S3_5_N_A1_15_HALF_B30      max    8.40748e+06   RMS    1.04226e+06   mean        15829.3  n  3000  (61.8ms)
//        T_DOUBLE_P_ZETA_S3_5_N_A1_15_HALF_B30    max        87729.7   RMS        7926.41   mean        93.2080  n  3000  (55.0ms)
//        T_BD_ZETA_S3_5_N_A1_15_HALF_B30          max        0.00000   RMS        0.00000   mean        0.00000  n  3000  (528ms)
//        T_BD_ZETA_S3_5_N_A40_99_HALF_B30         max        0.00000   RMS        0.00000   mean        0.00000  n  3000  (428ms)
//        T_DD_ZETA_S3_5_N_A1_15_HALF_B30          max        0.00000   RMS        0.00000   mean        0.00000  n  3000  (57.2ms)
//        T_DD_ZETA_S3_5_N_A40_99_HALF_B30         max        0.00000   RMS        0.00000   mean        0.00000  n  3000  (55.4ms)
//        T_DOUBLE_ZETA_ROOT_S3_21_N_A0_100        max    1.30515e+16   RMS    6.71498e+14   mean    2.99768e+13  n   642  (37.5ms)
//        T_DOUBLE_P_ZETA_ROOT_S3_21_N_A0_100      max    9.57925e+13   RMS    6.03802e+12   mean   -2.72521e+11  n   642  (18.2ms)
//        T_BD_ZETA_DOMAIN_NA_ROOTS                max        0.00000   RMS        0.00000   mean        0.00000  n  2640  (585ms)
//        T_DD_ZETA_DOMAIN_NA_ROOTS                max       0.638297   RMS      0.0158942   mean   -4.88173e-05  n  2640  (72.6ms)
//        ZETA_S1_4_A1_8                           max        1.29125   RMS       0.287148   mean     0.00943939  n  3000  (89.3ms)
//        ZETA_S1_4_A8_32                          max        1.74869   RMS       0.361734   mean     0.00183242  n  3000  (48.0ms)
//        ZETA_S1_4_A32_2147483648                 max        1.77377   RMS       0.467224   mean     0.00262765  n  3000  (32.4ms)
//        ZETA_S1_4_A0_1                           max        1.18864   RMS       0.316203   mean     0.00322568  n  3000  (31.7ms)
//        ZETA_S1_4_A0                             max       0.952404   RMS       0.108517   mean    -0.00255755  n  3000  (43.5ms)
//        ZETA_S4_32_A1_8                          max        1.03142   RMS       0.331588   mean     0.00607164  n  3000  (41.4ms)
//        ZETA_S1_19_A2147483648_1E16              max        1.76616   RMS       0.473537   mean      0.0109014  n  3000  (39.5ms)
//        ZETA_CONVERGENCE                         max        1.04351   RMS       0.169635   mean    -0.00212817  n 16836  (194ms)
//        ZETA_S20_1024_AP9_SUB_NORMAL_1023        max        1.89978   RMS       0.250231   mean     0.00651038  n  3000  (37.7ms)
//        ZETA_S20_1024_AP1_SUB_NORMAL_1040        max        1.48305   RMS       0.159991   mean     0.00413054  n  3000  (28.0ms)
//        ZETA_S20_1024_AP1_SUB_NORMAL_1053        max       0.895140   RMS       0.103818   mean    7.07467e-05  n  3000  (26.7ms)
//        ZETA_S20_1024_AP0_1_SUB_NORMAL_1073      max       0.500519   RMS     0.00913819   mean    0.000166840  n  3000  (27.6ms)
//        ZETA_2_POW_N1022                         max        1.13106   RMS       0.304065   mean    -0.00121807  n  1999  (5.91ms)
//        ZETA_2_POW_N1065                         max        0.00000   RMS        0.00000   mean        0.00000  n  1999  (4.23ms)
//        ZETA_2_POW_N1075                         max       0.500000   RMS      0.0250063   mean    -0.00125063  n  1999  (4.33ms)
//        ZETA_2_POW_1024                          max       0.995327   RMS       0.146570   mean     -0.0121086  n  2932  (3.99ms)
//        ZETA_DOMAIN                              max        1.96329   RMS       0.428365   mean     0.00334990  n 50000  (531ms)
//        ZETA_S2_4_N_A1_15                        max       0.949496   RMS       0.148541   mean    0.000791914  n  3000  (9.29ms)
//        ZETA_S2_4_N_A40_99                       max       0.922785   RMS       0.162374   mean    -0.00288761  n  3000  (9.94ms)
//        ZETA_S2_4_N_A1_15_B30                    max       0.509646   RMS      0.0130399   mean   -0.000336673  n  3000  (4.59ms)
//        ZETA_S2_4_N_A1_15_HALF_B30               max       0.722213   RMS       0.163069   mean     0.00255360  n  3000  (7.03ms)
//        ZETA_S3_5_N_A1_15                        max        0.00000   RMS        0.00000   mean        0.00000  n  3000  (60.7ms)
//        ZETA_S3_5_N_A40_99                       max        0.00000   RMS        0.00000   mean        0.00000  n  3000  (94.8ms)
//        ZETA_S3_5_N_A1_15_B30                    max        0.00000   RMS        0.00000   mean        0.00000  n  3000  (22.5ms)
//        ZETA_S3_5_N_A1_15_HALF_B30               max        0.00000   RMS        0.00000   mean        0.00000  n  3000  (25.8ms)
//        ZETA_S3_5_N_A40_99_HALF_B30              max        0.00000   RMS        0.00000   mean        0.00000  n  3000  (50.3ms)
//        ZETA_S6_50_N_A400_999_HALF_B3            max       0.517315   RMS      0.0207425   mean   -0.000509997  n  3000  (40.9ms)
//        ZETA_S7_51_N_A400_999_HALF_B3            max        0.00000   RMS        0.00000   mean        0.00000  n  3000  (56.9ms)
//        ZETA_DOMAIN_NA_ROOTS                     max       0.638297   RMS      0.0158942   mean   -4.88173e-05  n  2640  (56.7ms)

        /** The function. */
        private final DoubleBinaryOperator fun;

        /** The filenames containing the test data. */
        private final String[] filenames;

        /** The maximum allowed ulp. */
        private final double maxUlp;

        /** The maximum allowed RMS ulp. */
        private final double rmsUlp;

        /**
         * Create an instance.
         *
         * @param fun function to test
         * @param filename Filename of the test data
         * @param maxUlp maximum allowed ulp
         * @param rmsUlp maximum allowed RMS ulp
         */
        ZetaTestCase(DoubleBinaryOperator fun, String filename, double maxUlp, double rmsUlp) {
            this(fun, new String[] {filename}, maxUlp, rmsUlp);
        }

        /**
         * Create an instance.
         *
         * @param fun function to test
         * @param filenames Filenames of the test data
         * @param maxUlp maximum allowed ulp
         * @param rmsUlp maximum allowed RMS ulp
         */
        ZetaTestCase(DoubleBinaryOperator fun, String[] filenames, double maxUlp, double rmsUlp) {
            this.fun = fun;
            this.filenames = filenames;
            this.maxUlp = maxUlp;
            this.rmsUlp = rmsUlp;
        }

        @Override
        public DoubleBinaryOperator getFunction() {
            return fun;
        }

        @Override
        public String[] getFilenames() {
            return filenames;
        }

        @Override
        public double getTolerance() {
            return maxUlp;
        }

        @Override
        public double getRmsTolerance() {
            return rmsUlp;
        }
    }
    /**
     * Define the test cases for the extended precision zeta function.
     * This encapsulates the function to test, the expected maximum and RMS error, and
     * the resource file(s) containing the data.
     */
    private enum ExtZetaTestCase implements ExtendedPrecisionTestCase {
        // Prefix T_ for test code in this class.

        T_DD_ZETA_2_POW_N1075((s, a) -> HurwitzZetaTest.zeta(s, DD.of(a),
            Context.DD_DOUBLE_DOUBLE.withOptions(Context.EXT_POW_TERMS)),
            "hzeta_is_2p-1075.csv", 4, 0.3, 106),
        T_DD_ZETA_2_POW_N1075_SERIES((s, a) -> HurwitzZetaTest.zeta(s, DD.of(a), Context.DD_DOUBLE_DOUBLE),
            "hzeta_is_2p-1075.csv", 1.2, 0.25, 106),
        T_DD_ZETA_2_POW_N1075_AA((s, a) -> HurwitzZetaTest.zeta(s, DD.of(a),
            Context.DD_DOUBLE_DOUBLE.addOptions(Context.AA_SERIES | Context.AA_TERMS)),
            "hzeta_is_2p-1075.csv", 0.75, 0.2, 106),
        T_BD_ZETA_2_POW_N1075((s, a) -> HurwitzZetaTest.zeta(s, new BigDecimal(a), null, Context.BD_DOUBLE_DOUBLE),
            "hzeta_is_2p-1075.csv", 0.002, 0.0005, 106),
        T_DD_ZETA_2_POW_108((s, a) -> HurwitzZetaTest.zeta(s, DD.of(a),
            Context.DD_DOUBLE_DOUBLE.withOptions(Context.EXT_POW_TERMS)),
            "hzeta_is_2p108.csv", 0.5, 0.2, 106),
        T_DD_ZETA_2_POW_108_SERIES((s, a) -> HurwitzZetaTest.zeta(s, DD.of(a), Context.DD_DOUBLE_DOUBLE),
            "hzeta_is_2p108.csv", 0.5, 0.2, 106),
        T_DD_ZETA_2_POW_108_AA((s, a) -> HurwitzZetaTest.zeta(s, DD.of(a),
            Context.DD_DOUBLE_DOUBLE.addOptions(Context.AA_SERIES | Context.AA_TERMS)),
            "hzeta_is_2p108.csv", 0.5, 0.2, 106),
        T_BD_ZETA_2_POW_108((s, a) -> HurwitzZetaTest.zeta(s, new BigDecimal(a), null, Context.BD_DOUBLE_DOUBLE),
            "hzeta_is_2p108.csv", 0.0015, 0.0001, 106),
        T_DD_ZETA_DOMAIN((s, a) -> HurwitzZetaTest.zeta(s, DD.of(a),
            Context.DD_DOUBLE_DOUBLE.withOptions(Context.EXT_POW_TERMS)),
            DOMAIN_INT_RESOURCES, 12, 0.4, 106),
        T_DD_ZETA_DOMAIN_SERIES((s, a) -> HurwitzZetaTest.zeta(s, DD.of(a), Context.DD_DOUBLE_DOUBLE),
            DOMAIN_INT_RESOURCES, 2.1, 0.28, 106),
        T_DD_ZETA_DOMAIN_AA((s, a) -> HurwitzZetaTest.zeta(s, DD.of(a),
            Context.DD_DOUBLE_DOUBLE.addOptions(Context.AA_SERIES | Context.AA_TERMS)),
            DOMAIN_INT_RESOURCES, 1.4, 0.22, 106),
        T_BD_ZETA_DOMAIN((s, a) -> HurwitzZetaTest.zeta(s, new BigDecimal(a), null, Context.BD_DOUBLE_DOUBLE),
            DOMAIN_INT_RESOURCES, 0.002, 0.0005, 106);

//        JDK Temurin 25.472-b08
//        T_DD_ZETA_2_POW_N1075                    max        3.21055   RMS       0.231018   mean    0.000217374  n  1836  (366ms)
//        T_DD_ZETA_2_POW_N1075_SERIES             max        1.07517   RMS       0.187002   mean     -0.0102469  n  1836  (79.5ms)
//        T_DD_ZETA_2_POW_N1075_AA                 max       0.727524   RMS       0.166504   mean    -0.00772472  n  1836  (121ms)
//        T_BD_ZETA_2_POW_N1075                    max    0.000957469   RMS    0.000167214   mean   -6.04968e-06  n  1836  (362ms)
//        T_DD_ZETA_2_POW_108                      max       0.498345   RMS       0.170130   mean     0.00257063  n  1836  (51.6ms)
//        T_DD_ZETA_2_POW_108_SERIES               max       0.498345   RMS       0.170130   mean     0.00257063  n  1836  (31.8ms)
//        T_DD_ZETA_2_POW_108_AA                   max       0.498345   RMS       0.170130   mean     0.00257063  n  1836  (42.6ms)
//        T_BD_ZETA_2_POW_108                      max    0.000829996   RMS    8.29356e-05   mean   -3.30726e-06  n  1836  (189ms)
//        T_DD_ZETA_DOMAIN                         max        11.1641   RMS       0.310596   mean     0.00962076  n 100000  (1.67e+03ms)
//        T_DD_ZETA_DOMAIN_SERIES                  max        1.99449   RMS       0.245414   mean    -0.00191989  n 100000  (1.34e+03ms)
//        T_DD_ZETA_DOMAIN_AA                      max        1.28957   RMS       0.200600   mean    -0.00126764  n 100000  (1.38e+03ms)
//        T_BD_ZETA_DOMAIN                         max     0.00154672   RMS    0.000225566   mean   -4.48392e-06  n 100000  (5.88e+03ms)

        /** The function. */
        private final BiFunction<Integer, Double, BigDecimal> fun;

        /** The filenames containing the test data. */
        private final String[] filenames;

        /** The maximum allowed ulp. */
        private final double maxUlp;

        /** The maximum allowed RMS ulp. */
        private final double rmsUlp;

        /** Scale to apply to the relative error. */
        private final int scale;

        /**
         * Create an instance.
         *
         * @param fun function to test
         * @param filename Filename of the test data
         * @param maxUlp maximum allowed ulp
         * @param rmsUlp maximum allowed RMS ulp
         * @param scale scale to apply to the relative error
         */
        ExtZetaTestCase(BiFunction<Integer, Double, BigDecimal> fun, String filename,
            double maxUlp, double rmsUlp, int scale) {
            this(fun, new String[] {filename}, maxUlp, rmsUlp, scale);
        }

        /**
         * Create an instance.
         *
         * @param fun function to test
         * @param filenames Filenames of the test data
         * @param maxUlp maximum allowed ulp
         * @param rmsUlp maximum allowed RMS ulp
         * @param scale scale to apply to the relative error
         */
        ExtZetaTestCase(BiFunction<Integer, Double, BigDecimal> fun, String[] filenames,
            double maxUlp, double rmsUlp, int scale) {
            this.fun = fun;
            this.filenames = filenames;
            this.maxUlp = maxUlp;
            this.rmsUlp = rmsUlp;
            this.scale = scale;
        }

        @Override
        public BiFunction<Integer, Double, BigDecimal> getFunction() {
            return fun;
        }

        @Override
        public String[] getFilenames() {
            return filenames;
        }

        @Override
        public int scale() {
            return scale;
        }

        @Override
        public double getTolerance() {
            return maxUlp;
        }

        @Override
        public double getRmsTolerance() {
            return rmsUlp;
        }
    }

    // Test zeta implementation
    //
    // This class contains a parameterized version of the final implementation.
    // A context is used to configure the N and M parameters and enable features.
    // With all features enabled the result should match the final version.
    //
    // Other features were tested during development and removed from this version
    // to simplify the code:
    //
    // - Use of the power function to compute the tail terms. This did not improve
    // precision as the tail term is not required to ULP accuracy. Recycling an
    // existing power term is faster. Use of power for the tail term is an option in
    // the DD version where the power function can never underflow.
    // - Use of an extended precision sum in the tail. The tail term is not
    // required to high accuracy.
    // - Different updates to the tail power term. Either divide by (a+n) twice
    // or multiply by (a+n)^-2.
    // - Use of log-sum-exp to support sub-normal terms. This identifies the maximum
    // of a^-s and (a+n)^(1-s)/(s-1). This term dominates the result and all other
    // power terms are smaller and can be sub-normal. Remap the power function. In
    // this example a^-s is the major term:
    // pow(a + k, -s) = exp(-s * log(a + k))
    //                = exp(-s * log(a)) * exp(-s * log(a + k) + s * log(a))  [scaled]
    // The result can control error but does not outperform an implementation that scales
    // sub-normal terms. It may have higher runtime cost due to use of log+exp vs pow.
    // Also note that exp(log(x) * y) is not as accurate as pow(x, y).
    // - Computation of I = (a+n)^-(1+s) as (a+n)^-s * (a+n). When this term is the
    // major term this small modification increases error.
    //
    // Note: The method is sensitive to the initial loop over N to create S.
    // Under certain conditions the N cannot be too high if using an ascending
    // sum of k as the sum does not converge and later terms are added with
    // low precision.
    //
    // Better results are obtained using descending k. However this prevents
    // an early exit if the series is rapidly converging and the term (a+k)^-s
    // drops below machine epsilon of the sum.
    //
    // The tail series may be divergent depending on s and (a+N). This
    // can be mitigated by using a small M for the tail series before it diverges,
    // or increasing N so that the series sum contains most of the result
    // when s is large and the term (a+k)^-s is strongly converging. The tail
    // then contributes a negligible magnitude and is ignored when multiplied
    // by the scaling factor (a+N)^-s.

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)}.
     * See {@link HurwitzZeta} for the formula details.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     *
     * @param s Argument {@code s > 1}
     * @param a Argument {@code a > 0}
     * @param c Evaluation context.
     * @return zeta(s, a)
     */
    static double zeta(double s, double a, Context c) {
        return zeta(s, a, Double.NaN, c);
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)}.
     * See {@link HurwitzZeta} for the formula details.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     *
     * @param s Argument {@code s > 1}
     * @param a Argument {@code a > 0}
     * @param a0 {@code a^-s} (can be nan)
     * @param c Evaluation context.
     * @return zeta(s, a)
     */
    static double zeta(double s, double a, double a0, Context c) {
        // First term may be provided
        double t0 = Double.isNaN(a0) ? HurwitzZeta.safePow(a, -s) : a0;
        lastM = 0;

        // ------
        // Notes:
        // There are issues with the current implementation where it may compute
        // too many calls to power. This is the main overhead of the function
        // and ideally should be minimised if there is no loss of precision.
        // Target precision is 1 ULP when the result is dominated by
        // a converging series as this is the limit of Math.pow.
        // If the result is defined by small s then the I term (a+n)^(1-s) / (s-1)
        // dominates and the target precision is 2 ULP due to the divide
        // on a 1 ULP accurate power function.
        //
        // zeta(s, a) = a^-s + zeta(s, a+1)
        //
        // power term a^-s for a < 1 can be so large that it is the zeta result.
        // power term (a+1)^-s can never overflow and can be used to determine
        // the scale of the function. The current implementation does not use this
        // fact. It could compute (a+1)^-s and enable scaling only if both
        // a^-s and (a+1)^-s are required to compute the result and the later
        // is sub-normal.
        //
        // The scaled power is used if x^-y is < 2^-1022. But if it is larger
        // than 2^-1023 it may be consistently more accurate than the split power
        // which has a naive ulp of 4.5 to the true result (this may be lower at ~3.3).
        //
        // if a^-s > (a+1)^-s * 2^53 then the series has converged to 1 ULP
        // and we can use n=1 and evaluate the rest of the terms I and T.
        // If we add them in double-double precision and evaluate the rest using n=2
        // this requires another call to power which does not make sense to
        // gain 1 ULP.
        //
        // The extended power is used for very large s. When a = 1 the limit of
        // support is only required to be s=1075. If sub-normal support is required
        // then this limit extends to whatever the scaled tail is using, e.g. 1075 + 53.
        // When a<1 then the term a^s dominates and a+1^-s will not be used at s=1075.
        // So it should be optimised for maximum accuracy with small s and note used
        // when s > 1075 + 106 (or whatever support is used for the scaled tail).
        //
        // The limit for the asymptotic threshold is simple. The approximation
        // may work at lower a. Current tests fail at 1e8 but not 1e9 (> sqrt(2^53))
        // for the standard precision power.
        //
        // Decision to recompute scaled a^-s or (a+1)^-s if they are sub-normal
        // may be deferred until the terms are known to be required for the result.
        // In the asymptotic route a^-s may be sub normal but a^-(1+s) may not be
        // so can be computed and a^-s ignored rather than recomputed.
        //
        // If the power term is sub-normal with small s then the split power
        // has high error which is magnified by the division.
        // (a+n)^(1-s) / (s-1)
        // exp((1-s)*log(a+n) - log(s-1))  # 4 ulp
        // n=1 can use log1p. Only matters when a < 0 and here a^s dominates the result.
        // exp((1-s)*log1p(a) - log(s-1))
        // ------

        // For testing the tail convergence this supports return of the result
        // using the scaling of the tail series
        final double resultScale = c.isSet(Context.SCALED_RESULT | Context.TAIL_SCALING) ?
            UPSCALE_106 : 1;

        // The remaining terms cannot be added to a^-s when:
        // - a^-s is very large (can overflow if 0 <= a < 1). Nothing can be added in
        //   double-double precision, see LARGE_T0
        // - s is large, see SINGLE_TERM_S
        if (t0 >= LARGE_T0 || s >= SINGLE_TERM_S) {
            if (resultScale != 1 && t0 < Double.MIN_NORMAL) {
                // Scaled result requested: recompute to avoid the sub-normal precision of t0
                final double p = HurwitzZeta.safePow(a, -s * 0.5);
                return p * UPSCALE_106 * p;
            }
            return t0 * resultScale;
        }

        int n = c.getN();

        // Asymptotic behavior as a -> inf
        // https://dlmf.nist.gov/25.11#E43
        // When a is large the series cannot use a+k.
        // This reduces to N=0 (no series sum S): the I term and the first term of T.
        // Threshold so (a+N) <= 2^53.
        //
        // Tiny s trap using N=0.
        // zeta ~ a^(1-s) / (s-1) + a^-s / 2
        //      = a*a^-s / (s-1) + a^s / 2
        //      = a^s * (a / (s-1) + 0.5)
        //      = a^(1-s) * (1 / (s-1) + 1 / 2a)
        // When 0.5 cannot be added to a / (s-1) then N=0 is a good approximation.
        // a / (s - 1) > 2^52 : a > 2^52 * (s - 1)
        // As s -> 1 then a can reduce in magnitude until a ~ 1 and s ~ 1: a^-s -> 1 / a.
        // TODO: Test which option is better?
        // Relying on ti could be used before t0 is even computed.
        if (a > LARGE_APN - n || a * c.getEps() > s - 1) {
            // Note: If a^-s is sub-normal then a^(1-s)=(a^-s * a) may not be
            // sub-normal as a is large. Compute using pow.
            double ti;
            if (c.isSet(Context.SUB_NORMAL_SUM) && t0 < SCALED_SUM_THRESHOLD) {
                // Large a. The tiny s trap cannot reach here as t0 -> 1/a.
                // Avoid computing the division with a sub-normal term
                if (t0 * a < SCALED_SUM_THRESHOLD) {
                    ti = Math.pow(a, (1 - s) * 0.5);
                    ti = 2 * ti * UPSCALE_916 * ti / (s - 1);
                } else {
                    ti = 2 * UPSCALE_916 * Math.pow(a, 1 - s) / (s - 1);
                }
                // Recompute t0. Is this worth the cost? The maximum overlap
                // between ti and t0 * 0.5 is small.
                t0 = Math.pow(a, -s * 0.5);
                t0 = t0 * UPSCALE_916 * t0;
                //t0 *= UPSCALE_916;
                return (ti + t0) * 0.5 * (DOWNSCALE_916 * resultScale);

//                // Do not recompute t0 and rely on ti having double precision
//                if (t0 * a < Double.MIN_NORMAL) {
//                    ti = Math.pow(a, (1 - s) * 0.5);
//                    ti = ti * UPSCALE_1022 * ti;
//                } else {
//                    ti = UPSCALE_1022 * Math.pow(a, 1 - s);
//                }
//                return ti * (1 / (s - 1) + 1 / (2 * a)) * Double.MIN_NORMAL;
            }
            // Compute (2 * ti + t0) * 0.5 to avoid (ti + t0 * 0.5) losing a bit on sub-normal t0
            ti = 2 * Math.pow(a, 1 - s) / (s - 1);
            return (ti + t0) * 0.5 * resultScale;
        }

        // Now any (a+n)^-s cannot overflow and the sum cannot overflow

        // Methods are used to increase precision
        // 1. Extended precision summation (low cost)
        // 2. Extended precision power function using round-off from (a+k) (selectively applied)
        // 3. Computation of sub-normal power terms in parts (low cost)
        // 4. Scaling for sub-normal tail terms (no cost)
        // 5. Adding series terms in magnitude order (no cost)
        //
        // Options 1-4 must be enabled by the context.
        //
        // Option 5 requires reversal of the summation loop and is not supported.
        // Testing shows that forward summation loses precision unless performed in
        // extended precision. The sum must stop not at 2^-53 of the current sum but well
        // past it (e.g. another 10 bits) otherwise a slowly converging sum will have
        // errors without computing I and T.
        // TODO:
        // Create a test to sample within the zeta domain for each power of 2 below 2^53
        // and histogram the N required for convergence compared to the N used by the
        // current implementation.

        // Note: s < SINGLE_TERM_S so the extended precision power can be limited to |z| < 350.
        PowOperator pow = c.isSet(Context.EXT_POW_TERMS) ? Context::extPowxpn : Context::stdPow;
        // Power function for the series (allows switching to a faster pow)
        PowOperator powSeries = c.isSet(Context.EXT_POW_SERIES) ? Context::extPowxpn : Context::stdPow;

        // Check the extended precision power can be used.
        // If there is no round-off from (a+n) use standard precision.
        if (DD.ofSum(a, n).lo() == 0) {
            pow = powSeries = Context::stdPow;
        }

        // TODO:
        // Find a data line where the first term is normal and the next term is sub-normal.
        // Do we have this already?

        // Scaled power for the series sum to support sub-normal terms.
        // This includes early-exit traps for when s is too large and the value is zero or t0.
        PowOperator powS = powSeries;
        boolean scaledSum = false;
        final double originalT0 = t0;
        double t1;
        if (c.isSet(Context.SUB_NORMAL_SUM)) {
            // Check t0
            // Recompute scaled t0 if applicable.
            if (t0 < SCALED_SUM_THRESHOLD) {
                t0 = Math.pow(a, -s * 0.5);
                t0 = t0 * UPSCALE_1022 * t0;
                if (t0 == 0) {
                    // I = (a+n)^(1-s) / (s-1) = (a+n)^-s * (a+n) / (s-1)
                    // For any s > 1 the I term is not 2^1022 larger than a^-s.
                    // The max is ~ 2^53 with a~2^53 and s~1.
                    // No need to compute I
                    return 0;
                }
                scaledSum = true;
                // Redefine the series power function
                PowOperator originalPowSeries = powSeries;
                powS = (x, y, z) -> {
                    final double p = originalPowSeries.apply(x, y, z * 0.5);
                    return p * UPSCALE_1022 * p;
                };
            }

            // Compute t1 = (a+1)^-s. This may be scaled or unscaled.
            t1 = powS.apply(a, 1, -s);
            if (t1 < Double.MIN_VALUE) {
                // If t0 was sub-normal then return t0 as t1 cannot be added.
                // If t0 was normal check if a sub-normal term can be added
                // otherwise s is very large and the result is t0 to 1 ULP.
                if (scaledSum) {
                    // Ideally return originalT0. But we must support result scaling.
                    if (resultScale == 1) {
                        return originalT0;
                    }
                    // Here we must return the best we can compute for t0 * 2^106
                    return scaledSum ? t0 * DOWNSCALE_916 : originalT0 * UPSCALE_106;
                }
                t0 *= UPSCALE_1022;
                scaledSum = true;
                // Redefine the series power function
                PowOperator originalPowSeries = powSeries;
                powS = (x, y, z) -> {
                    final double p = originalPowSeries.apply(x, y, z * 0.5);
                    return p * UPSCALE_1022 * p;
                };
                t1 = powS.apply(a, 1, -s);
            }
        } else {
            t1 = powSeries.apply(a, 1, -s);
        }

//        // TODO - Remove original
//        // If t0 is sub-normal the summation S is of sub-normal terms.
//        // Avoid by using: scale * x^y = x^(y/2) * scale * x^(y/2).
//        final boolean scaledSum = c.isSet(Context.SUB_NORMAL_SUM) && t0 < Double.MIN_NORMAL;
//        if (scaledSum) {
//            // Re-compute t0 using scaling
//            t0 = Math.pow(a, -s * 0.5);
//            t0 = t0 * UPSCALE_1022 * t0;
//            if (t0 == 0) {
//                // For any s > 1 the I term is not 2^1022 larger than a^-s.
//                // No need to compute 2^-1022 * powS.apply(a, N, 1 - s) / (s - 1).
//                return 0;
//            }
//            // Only the power function for the series is scaled
//            PowOperator originalPowSeries = powSeries;
//            powS = (x, y, z) -> {
//                final double p = originalPowSeries.apply(x, y, z * 0.5);
//                return p * UPSCALE_1022 * p;
//            };
//        } else {
//            powS = powSeries;
//        }

        // Here we compute the entire evaluation of the series N terms.
        // If t1 cannot be added to t0 reduce n.
        if (t1 < t0 * c.getEps()) {
            // This still requires evaluation of the I term which may dominate with small s
            n = 2;
        }
        double p = powS.apply(a, n, -s);

        // We always use a DD sum. If not using extended precision
        // we add in double precision and create a new DD.
        BiFunction<DD, Double, DD> add = c.isSet(Context.EXT_SUM) ?
            DD::add :
            (x, y) -> DD.of(x.hi() + y);

        // Continue optional sub-normal support
        if (c.isSet(Context.SUB_NORMAL_SUM)) {
            if (p < SCALED_SUM_THRESHOLD && !scaledSum) {
                // The final term is sub-normal.
                // If this occurs when the scaled sum has been activated then:
                // - the series is very strongly converging and the result is t0
                // - the zeta result is dominated by the I term for small s
                //   after summing many sub-normal terms and the full
                //   evaluation is required.
                // Activate scaling when possible. Very strongly converging series use n=2.
                if (t0 < 1) {
                    t0 *= UPSCALE_1022;
                    t1 *= UPSCALE_1022;
                    scaledSum = true;
                    // Redefine the series power function
                    PowOperator originalPowSeries = powSeries;
                    powS = (x, y, z) -> {
                        final double pp = originalPowSeries.apply(x, y, z * 0.5);
                        return pp * UPSCALE_1022 * pp;
                    };
                    p = powS.apply(a, n, -s);
                }
            }
        }

        // Initialise sum with the first tail term
        DD sum = DD.of(0.5 * p);
        // S : k in [0, n-1]
        // Note k=0,1 already computed as t0,t1
        for (int k = n - 1; k > 1; k--) {
            // Descending k sums in order of magnitude for increased precision
            sum = add.apply(sum, powS.apply(a, k, -s));
        }
        sum = add.apply(sum, t1);

        // I: (a+n)^(1-s) / (s-1) = (a+n)^-s * (a+n) / (s-1)
        // Note: This term represents the sum of the remaining terms to infinity.
        // For S ~ I and I to be sub-normal requires a sum of 9 sub-normal terms.
        // Only compute scaled when the sum is scaled: a^-s is sub-normal and a < 2^53
        // (asymptotic case) hence s > 2 and division by (s-1) is safe.
        double ti;
        if (scaledSum) {
            // Determine if (a+n)^(1-s) is sub-normal and compute in parts.
            // p is scaled by 2^1022: compare with the scaled threshold (2^-1022 * 2^1022 = 1)
            if (p * (a + n) < SCALED_SUM_THRESHOLD * UPSCALE_1022) {
                // Note: This must use the pow for the main terms and apply scaling
                // as powS may be standard precision
                ti = pow.apply(a, n, (1 - s) * 0.5);
                ti = ti * UPSCALE_1022 * ti;
            } else {
                ti = UPSCALE_1022 * pow.apply(a, n, 1 - s);
            }
            ti /= s - 1;
            // Add in magnitude order. When a in [0, 1] it may be the dominant term.
            // Note: This makes a measurable difference to the RMS error when the summation
            // is in single precision. When in double-double precision the difference
            // cannot be measured with the test resources.
            if (t0 > ti) {
                sum = add.apply(sum, ti);
                sum = add.apply(sum, t0);
            } else {
                sum = add.apply(sum, t0);
                sum = add.apply(sum, ti);
            }
            // Partial downscale of the sum. The tail can use normal numbers.
            sum = DD.ofSum(sum.hi() * DOWNSCALE_916, sum.lo() * DOWNSCALE_916);
        } else {
            ti = pow.apply(a, n, 1 - s) / (s - 1);
            // Add in magnitude order
            if (t0 > ti) {
                sum = add.apply(sum, ti);
                sum = add.apply(sum, t0);
            } else {
                sum = add.apply(sum, t0);
                sum = add.apply(sum, ti);
            }
            // Upscale the sum so the tail can use normal numbers
            sum = DD.ofSum(sum.hi() * UPSCALE_106, sum.lo() * UPSCALE_106);
        }

        // T
        // The following recycles the power term p: (a+n)^-(2k-1+s) using division by (a+N)^2.
        // This incorporates the factor for T, (a+n)^-s, into the sum terms.
        // The first power is (a+n)^-(1+s) not (a+n)^-1.
        //
        // If a or s are large then (a+n)^-(2k-1+s) will underflow.
        // We can downscale the rising factorial (always above 1)
        // and upscale p (always below 1) by the same amount.
        // Scaling could dynamically use the exponent of f and p. Here we use
        // fixed scaling which can be pre-applied to a possible sub-normal
        // power term. This allows a few terms of the tail to be computed
        // when the zeta result or terms are sub-normal and a significant
        // improvement in accuracy for sub-normal results.
        //
        // The loop will exit immediately if p = (a+n)^-(1-s) = 0:
        // Extend support for large s by computing sub-normal (a+n)^-(1+s)
        // in parts with fixed scaling:
        //   scale * (a+n)^-(1+s) = (a+n)^-(1+s)/2 * scale * (a+n)^-(1+s)/2
        // The limit on (1+s):
        //   9^-(1+s) = 2^-(1075+1022) : 1+s = log(2)/log(9) * (1075+1022) = 662
        //
        // Rising factorial term : (s)_{2k-1}
        // The maximum s is < 662.
        // (662)_{2k-1}; k=53 = Pochammer(662, 105) = 3.96e299
        // The rising factorial will not overflow for k <= 53 before (a+n)^-(1+s) is
        // zero. This is within the length of table F.
        // For larger s where p=0 the loop exits immediately.
        //
        // Note that downscaling of f does not match upscaling of p. The mismatch of 2^106
        // allows the tail to sum normal terms and converge on a normal number.
        // Due to a prior check on large a^-s the zeta result cannot be above 2^106 and
        // overflow cannot occur.
        double f = s * DOWNSCALE_916;
        // 2k - 1
        double k2 = 1;

        // Use to divide by (a+n)^2
        final double apn = DD.ofSum(a, n).square().hi();

        // Scaled power term (a+n)^-(1+s).
        // The tail is expected to be a small contribution to the result.
        // This term is not required to high accuracy so compute as
        // (a+n)^-s / (a+n).
        if (scaledSum) {
            p /= a + n;
        } else {
            // Power term was not scaled.
            // Note if p < MIN_NORMAL this is inexact. The smallest s for this to occur
            // is (2^-53)^-s < 2^-1022 : s = 1022/53 ~ 19.28. In this case the tail
            // is not required to high accuracy.
            p = UPSCALE_1022 * p / (a + n);
        }

        // The result is 2^106 too high.
        // Remove this scaling unless the scaled result has been requested.
        // The result scale is only changed when tail scaling is active.
        double downscale = resultScale == 1 ? DOWNSCALE_106 : 1;
        if (!c.isSet(Context.TAIL_SCALING)) {
            // Currently: p * 2^1022; f * 2^-916; sum * 2^106
            // The terms sum is 2^106 too large. This allows the tail sum to use
            // normal numbers and converge on a normal result.
            // Disable this scaling. The function will readily underflow when
            // the tail power term is sub-normal and there can be significant
            // loss of precision if the tail was required.
            p *= 0x1p-1022;
            f = s;
            sum = DD.ofSum(sum.hi() * DOWNSCALE_106, sum.lo() * DOWNSCALE_106);
            downscale = 1;
        }

        // Sum of an alternating series as each F changes sign.
        // Sum until terms will not impact the result.
        // Note: an extended precision sum here has no effect on the final result.
        final double stop = sum.hi() * c.getEps();
        double tsum = 0;
        int i;
        for (i = 0; i < c.getM(); i++) {
            final double t = f * p * F[i];
            // Stop before a term that cannot change the result
            if (Math.abs(t) <= stop) {
                break;
            }
            tsum += t;
            // Update (a+n)^-(2k-1+s)
            p /= apn;
            // f = s * (s+1) * (s+2) * ... * (s+2k-2)
            f *= s + k2;
            k2 += 1.0;
            f *= s + k2;
            k2 += 1.0;
        }
        // Used to histogram convergence when testing
        lastM = i;
        M[i]++;
        return add.apply(sum, tsum).hi() * downscale;
    }

    // Forward summation zeta implementation (development).
    //
    // A lean version of the test implementation with all accuracy features enabled
    // (extended precision power and sum, sub-normal support, tail scaling) and no Context.
    // The series sum S is computed in ascending k using a double-double sum:
    // - Each step checks a bound on the remainder of the series (I and T) and exits
    //   early when it cannot change the result.
    // - Scaling for sub-normal terms is activated by the first term below
    //   SCALED_SUM_THRESHOLD. Normal terms use a single (extended precision) pow; only
    //   sub-normal terms use the split power.
    // - If not converged after N terms the I and T terms are computed at (a+N).

    /** Maximum number of terms N for the forward summation zeta implementation. */
    private static final int FORWARD_N = 9;
    /** Maximum number of tail terms M for the forward summation zeta implementation. */
    private static final int FORWARD_M = 15;
    /** Relative convergence threshold for the series sum of the forward summation
     * zeta implementation. The remainder bound must be below this fraction of the sum. */
    private static final double FORWARD_CONVERGED = 0x1p-56;
    /** Relative convergence threshold for the tail series of the forward summation
     * zeta implementation. */
    private static final double FORWARD_TAIL_EPS = 0x1p-53;
    /** Count of power function evaluations in the last call to the forward summation
     * zeta implementation. A split power is one evaluation (the half power is squared by
     * multiplication); a term recomputed as a split power after a sub-normal result
     * counts 2. Used for testing. */
    private static int forwardPowCount;
    /** Number of series terms summed (k) in the last call to the forward summation
     * zeta implementation; -1 if the I and T terms were computed; -2 for the asymptotic
     * approximation; -3 if the asymptotic result is zero; -4 for the Euler-Maclaurin
     * sum with N=0; 0 for a single term trap. Used for testing. */
    private static int forwardExitK;
    /** Number of terms of the Euler-Maclaurin correction series (N=0) evaluated in the
     * last call to the forward summation zeta implementation; 0 if not attempted.
     * Used for testing. */
    private static int forwardEm0Terms;
    /** Relative convergence threshold for the Euler-Maclaurin correction series (N=0).
     * Terms are compared to {@code 1 / (s-1)} which is a lower bound for the sum. */
    private static final double EM0_CONVERGED = 0x1p-56;

    /**
     * Options for the forward summation zeta implementation.
     */
    static final class ForwardContext {
        /** Default options. */
        static final ForwardContext DEFAULT = new ForwardContext(16, true);
        /** Options with the Euler-Maclaurin sum with N=0 disabled. The legacy asymptotic
         * route is used: {@code a > 2^53 - N} or {@code a * 2^-53 > s - 1}. */
        static final ForwardContext NO_EM0 = new ForwardContext(-1, true);

        /** Maximum number of terms M of the Euler-Maclaurin correction series with N=0.
         * Use 0 for no correction terms (the asymptotic approximation when the B2 term is
         * negligible). Use a negative value for the legacy asymptotic route. */
        private final int m;
        /** Set to true to stop the correction series when the terms stop decreasing.
         * The series is asymptotic: once the terms increase it cannot converge. */
        private final boolean divergenceExit;

        /**
         * @param m Maximum number of terms (negative for the legacy asymptotic route).
         * @param divergenceExit Stop when the terms stop decreasing.
         */
        ForwardContext(int m, boolean divergenceExit) {
            this.m = m;
            this.divergenceExit = divergenceExit;
        }

        /**
         * @param terms Maximum number of terms (negative for the legacy asymptotic route).
         * @return a new instance
         */
        ForwardContext withM(int terms) {
            return new ForwardContext(terms, divergenceExit);
        }

        /**
         * @param exit Stop when the terms stop decreasing.
         * @return a new instance
         */
        ForwardContext withDivergenceExit(boolean exit) {
            return new ForwardContext(m, exit);
        }

        @Override
        public String toString() {
            return (m < 0 ? "legacy" : "M=" + m) + (divergenceExit ? "" : " (no divergence exit)");
        }
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)} using a forward
     * summation of the series with early exit on convergence.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     *
     * @param s Argument {@code s > 1}
     * @param a Argument {@code a > 0}
     * @return zeta(s, a)
     */
    static double zetaForward(double s, double a) {
        return zetaForward(s, a, ForwardContext.DEFAULT);
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)} using a forward
     * summation of the series with early exit on convergence.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     *
     * @param s Argument {@code s > 1}
     * @param a Argument {@code a > 0}
     * @param fc Options.
     * @return zeta(s, a)
     */
    static double zetaForward(double s, double a, ForwardContext fc) {
        forwardPowCount = 0;
        forwardEm0Terms = 0;

        // Euler-Maclaurin sum with N=0 if the correction series converges.
        // This includes the asymptotic behaviour as a -> inf, or tiny s:
        // zeta ~ a^(1-s) / (s-1) + a^-s / 2 = a^(1-s) * (1 / (s-1) + 1 / (2a))
        // Requires a > 2 so a^(1-s) is not close to 1 (Math.pow is accurate).
        // Legacy route: a > 2^53 - N, or tiny s (s - 1 >= 2^-52 so a > (s - 1) * 2^53 >= 2).
        if (fc.m < 0 ? a > LARGE_APN - FORWARD_N || a * FORWARD_TAIL_EPS > s - 1 : a > 2) {
            // Limit M to the table of factors (term M+1 is checked for convergence)
            final int m = Math.min(Math.max(0, fc.m), F.length - 1);
            final double z = zetaEm0(s, a, m, fc.divergenceExit);
            if (!Double.isNaN(z)) {
                return z;
            }
        }

        // First term
        double t0 = HurwitzZeta.safePow(a, -s);
        forwardPowCount = 1;
        forwardExitK = 0;

        // The remaining terms cannot be added to a^-s when:
        // - a^-s is very large (can overflow if 0 <= a < 1), see LARGE_T0
        // - s is large, see SINGLE_TERM_S
        if (t0 >= LARGE_T0 || s >= SINGLE_TERM_S) {
            return t0;
        }

        // Now any (a+k)^-s cannot overflow and the sum cannot overflow.
        // s > 1 + a * 2^-53 so the division by (s-1) is safe.
        // Reciprocal used for the convergence bound (not required to be exact).
        final double rs1 = 1 / (s - 1);

        // Extended precision power when (a+k) has round-off. The exponent is limited
        // to |z| < 350 by the single term trap. This avoids any requirement for safePow.
        final PowOperator pow = DD.ofSum(a, FORWARD_N).lo() == 0 ?
            Context::stdPow :
            Context::extPowxpn;

        // Scaling: if active, all terms and the sum are scaled by 2^1022.
        boolean scaled = false;
        if (t0 < SCALED_SUM_THRESHOLD) {
            t0 = Math.pow(a, -s * 0.5);
            t0 = t0 * UPSCALE_1022 * t0;
            forwardPowCount++;
            if (t0 == 0) {
                // The I term is not 2^1022 larger than a^-s for any s > 1
                return 0;
            }
            scaled = true;
        }

        // S : forward sum of k in [0, N-1]. The term k=N is computed and used for I and T.
        DD sum = DD.of(t0);
        double p = 0;
        for (int k = 1; k <= FORWARD_N; k++) {
            double t;
            if (scaled) {
                t = scaledPow(pow, a, k, -s);
            } else {
                t = pow.apply(a, k, -s);
                forwardPowCount++;
                if (t < SCALED_SUM_THRESHOLD) {
                    // First sub-normal term: activate scaling.
                    // The sum is below ~2^-920 (it has not converged with a sub-normal term
                    // for s > 19.3) so scaling by 2^1022 cannot overflow and is exact.
                    sum = DD.ofSum(sum.hi() * UPSCALE_1022, sum.lo() * UPSCALE_1022);
                    t = scaledPow(pow, a, k, -s);
                    scaled = true;
                }
            }
            if (k == FORWARD_N) {
                // (a+N)^-s
                p = t;
                break;
            }
            sum = sum.add(t);
            // Convergence: the remainder of the series is bounded by the next term and an
            // integral:  sum_{j>k} (a+j)^-s <= t_{k+1} * (1 + (a+k+1) / (s-1))
            //                               <= t_k * (1 + (a+k+1) / (s-1))
            if (t * (1 + (a + k + 1) * rs1) < FORWARD_CONVERGED * sum.hi()) {
                forwardExitK = k;
                return scaled ? sum.hi() * Double.MIN_NORMAL : sum.hi();
            }
        }
        forwardExitK = -1;

        // Not converged: compute the I and T terms at x = a + N.
        final int n = FORWARD_N;
        final double x = a + n;

        // I: (a+n)^(1-s) / (s-1)
        double ti;
        if (scaled) {
            // Determine if (a+n)^(1-s) is sub-normal and compute in parts.
            // p is scaled by 2^1022: compare with the scaled threshold (2^-1022 * 2^1022 = 1)
            if (p * x < SCALED_SUM_THRESHOLD * UPSCALE_1022) {
                ti = scaledPow(pow, a, n, 1 - s);
            } else {
                ti = UPSCALE_1022 * pow.apply(a, n, 1 - s);
                forwardPowCount++;
            }
        } else {
            ti = pow.apply(a, n, 1 - s);
            forwardPowCount++;
        }
        // Use a division (not the reciprocal rs1) for accuracy when I is the dominant term
        ti /= s - 1;

        // T: first term (a+n)^-s / 2, then the tail series
        sum = sum.add(ti).add(0.5 * p);

        // The tail converges on a normal number using a sum scaled by 2^106.
        // Currently: sum is either 2^1022 (scaled) or 1 (unscaled).
        if (scaled) {
            sum = DD.ofSum(sum.hi() * DOWNSCALE_916, sum.lo() * DOWNSCALE_916);
            p /= x;
        } else {
            sum = DD.ofSum(sum.hi() * UPSCALE_106, sum.lo() * UPSCALE_106);
            p = UPSCALE_1022 * p / x;
        }
        // Power term (a+n)^-(1+s) * 2^1022 and rising factorial scaled by 2^-916.
        double f = s * DOWNSCALE_916;
        double k2 = 1;
        final double apn = DD.ofSum(a, n).square().hi();
        final double stop = sum.hi() * FORWARD_TAIL_EPS;
        double tsum = 0;
        for (int i = 0; i < FORWARD_M; i++) {
            final double t = f * p * F[i];
            tsum += t;
            if (Math.abs(t) <= stop) {
                break;
            }
            p /= apn;
            f *= s + k2;
            k2 += 1.0;
            f *= s + k2;
            k2 += 1.0;
        }
        return sum.add(tsum).hi() * DOWNSCALE_106;
    }

    /**
     * Compute the Hurwitz zeta function using the Euler-Maclaurin sum with N=0 (no
     * series terms):
     *
     * <pre>
     * zeta(s, a) = a^(1-s) * [1 / (s-1) + 1 / (2a) + sum_{k>=1} c_k]
     * c_k = B_2k / (2k)! * (s)_(2k-1) * a^-2k
     * </pre>
     *
     * <p>The bracket does not require a power function. It is evaluated first and the
     * single power {@code a^(1-s)} is computed only if the correction series converges.
     * The remainder after a term is bounded by 2 times the first omitted term.
     * If the first correction term {@code c_1} is negligible this is the asymptotic
     * approximation for large {@code a}, or tiny {@code s}.
     *
     * <p>With corrections the terms {@code 1/(s-1)}, {@code 1/(2a)} and {@code c_1} are
     * summed in double-double precision; the remaining correction terms in double
     * precision. The product with the power is rounded once.
     *
     * <p>Overflow and underflow: after the zero test {@code s < 2^53} ({@code s - 1} is
     * exact) and {@code (s+2k-1)(s+2k)} cannot overflow. If {@code a^2} overflows then
     * {@code g = 0} and the series converges at k=1. The convergence threshold is
     * {@code >= 2^-56 / (s-1)} and one term reduces by at most ~2^-111, so the term
     * that ends the series is normal. The double-double bracket is used only if
     * {@code c_1 >= 2^-50} times the threshold, i.e. {@code a < ~2^66}, so the
     * double-double operations on {@code a} cannot overflow. With the divergence exit
     * the terms are decreasing and bounded by {@code c_1}.
     *
     * @param s Argument {@code s > 1}
     * @param a Argument {@code a > 2}
     * @param m Maximum number of correction terms.
     * @param divergenceExit Stop when the terms stop decreasing.
     * @return zeta(s, a), or NaN if the correction series did not converge
     * (the minimum correction term evaluated is stored in {@code dynamicMinTerm})
     */
    private static double zetaEm0(double s, double a, int m, boolean divergenceExit) {
        return zetaEm0(s, a, m, divergenceExit, false);
    }

    /**
     * Compute the Hurwitz zeta function using the Euler-Maclaurin sum with N=0.
     * See {@link #zetaEm0(double, double, int, boolean)}.
     *
     * <p>With the pole option {@code a^(1-s)} close to 1 is computed as the double-double
     * {@code 1 + expm1(w)}, {@code w = (1-s) ln a}, if {@code |w| < POLE_W} (as
     * HurwitzZeta).
     *
     * @param s Argument {@code s > 1}
     * @param a Argument {@code a > 2}
     * @param m Maximum number of correction terms.
     * @param divergenceExit Stop when the terms stop decreasing.
     * @param pole Compute {@code a^(1-s)} near the pole as {@code 1 + expm1(w)}.
     * @return zeta(s, a), or NaN if the correction series did not converge
     * (the minimum correction term evaluated is stored in {@code dynamicMinTerm})
     */
    private static double zetaEm0(double s, double a, int m, boolean divergenceExit, boolean pole) {
        // Zero result. Integral bound: zeta <= a^-s + a^(1-s) / (s-1).
        // a^(1-s) <= 2^(-e * (s-1)) with e = exponent(a) (a >= 2^e, e >= 1)
        // 1 / a <= 2^-e; 1 / (s-1) <= 2^-g with g = exponent(s-1)
        // zeta <= 2^(-e * (s-1)) * 2^(1 - min(e, g))
        // The result is below 2^-1075 (rounds to 0) when e * (s-1) > 1076 - min(e, g).
        // A margin of 2 allows for rounding of the product.
        // This includes all s >= 2^53, and all s >= SINGLE_TERM_S when a > 2^53.
        final int e = Math.getExponent(a);
        if ((s - 1) * e > 1078 - Math.min(e, Math.getExponent(s - 1))) {
            forwardExitK = -3;
            return 0;
        }

        final double a2 = a * a;
        // 1 / (s-1) is a lower bound for the bracket: the corrections sum is positive
        final double stop = EM0_CONVERGED / (s - 1);
        // g = (s)_(2k-1) * a^-2k
        double g = s / a2;
        double previous = Double.POSITIVE_INFINITY;
        final double c1 = Math.abs(F[0] * g);
        // Correction terms k >= 2 in double precision
        double sum = 0;
        int k = 1;
        for (;; k++) {
            final double c = Math.abs(F[k - 1] * g);
            if (c < stop) {
                break;
            }
            // Correction terms 1 to k are required
            if (k > m) {
                forwardEm0Terms = k;
                dynamicMinTerm = Math.min(previous, c);
                return Double.NaN;
            }
            if (divergenceExit && c >= previous) {
                // Asymptotic series: once the terms increase they cannot converge
                forwardEm0Terms = k;
                dynamicMinTerm = previous;
                return Double.NaN;
            }
            if (k >= 2) {
                sum += F[k - 1] * g;
            }
            previous = c;
            g *= (s + 2 * k - 1) * (s + 2 * k) / a2;
        }
        forwardEm0Terms = k;

        // s - 1 is exact (s < 2^53).
        final DD f;
        // c_1 is included in the bracket unless negligible. This avoids up to ~0.1 ulp
        // error from omitting a term just below the convergence threshold.
        // A negligible c_1 (a > ~2^33) uses no corrections: a may be very large and the
        // double-double operations on a could overflow.
        if (k == 1 && c1 < stop * 0x1p-50) {
            // No corrections: asymptotic approximation. a may be very large.
            forwardExitK = -2;
            f = DD.fromQuotient(1, s - 1).add(0.5 / a);
        } else {
            // Bracket: 1/(s-1) + 1/(2a) + s / (12 a^2) in double-double, then the corrections.
            // Here c_1 >= 2^-50 * stop so a < ~2^66 and the double-double operations are safe.
            forwardExitK = -4;
            // Avoid double-double division: a and s - 1 are exact.
            final DD ra = DD.fromQuotient(1, a);
            f = DD.fromQuotient(1, s - 1)
                .add(ra.multiply(0.5))
                .add(ra.square().multiply(DD.fromQuotient(s, 12)))
                .add(sum);
        }
        // Near the pole a^(1-s) is close to 1: 1 + expm1(w) in double-double precision.
        // Here a > 2 so the bound on |log2(a)| is the exponent e.
        dynamicPole = false;
        if (pole && (s - 1) * e <= POLE_SKIP) {
            final DD pd = polePow(s, a, 0);
            if (pd != null) {
                dynamicPole = true;
                forwardEm0P = pd.hi();
                return f.multiply(pd).hi();
            }
        }
        // a > 2 so a^(1-s) is not close to 1 and Math.pow is accurate.
        // If a^(1-s) is sub-normal then the bracket is small: the absolute error of the
        // sub-normal power is not increased and no split power is required.
        final double p = Math.pow(a, 1 - s);
        forwardPowCount++;
        forwardEm0P = p;
        if (p < SCALED_SUM_THRESHOLD) {
            // Sub-normal power: limited relative precision. The product would round twice
            // (p, then the result) and can be incorrectly rounded close to a tie.
            // Recompute as a split power with full relative precision:
            // a^(1-s) * 2^1022 = a^((1-s)/2) * 2^1022 * a^((1-s)/2).
            // The scaled power is normal and the scaled result is above ~2^-53 (the bracket
            // is above 1 / (s-1) and s < 2^53) so the double-double product is exact.
            // The final scaling rounds once.
            final double h = Math.pow(a, (1 - s) * 0.5);
            forwardPowCount++;
            return f.multiply(h * UPSCALE_1022 * h).hi() * Double.MIN_NORMAL;
        }
        // The double-double product is exact only if its low part is not sub-normal.
        // If the result is below ~2^-968 the low part loses precision and the high part
        // can be wrong by up to 1 ulp. Compute using p scaled by 2^106 (exact).
        // The final scaling rounds once if the result is sub-normal.
        if (p * f.hi() < DD_PRODUCT_THRESHOLD) {
            return f.multiply(p * UPSCALE_106).hi() * DOWNSCALE_106;
        }
        return f.multiply(p).hi();
    }

    /**
     * Compute {@code (a+k)^z * 2^1022} using the split power
     * {@code (a+k)^(z/2) * 2^1022 * (a+k)^(z/2)}.
     *
     * @param pow Power function
     * @param a Argument a
     * @param k Argument k
     * @param z Exponent z
     * @return the scaled power
     */
    private static double scaledPow(PowOperator pow, double a, int k, double z) {
        final double p = pow.apply(a, k, z * 0.5);
        forwardPowCount++;
        return p * UPSCALE_1022 * p;
    }

    /** Exit type of the last call to the dynamic zeta implementation: single term
     * {@code a^-s} (s >= SINGLE_TERM_S or {@code a^-s >= LARGE_T0}). */
    private static final int DYN_EXIT_SINGLE_TERM = 0;
    /** Exit type: zero result. */
    private static final int DYN_EXIT_ZERO = 1;
    /** Exit type: Euler-Maclaurin sum with N=0 ({@link #zetaEm0}) with no corrections
     * (asymptotic approximation for large a). */
    private static final int DYN_EXIT_EM0_ASYMPTOTIC = 2;
    /** Exit type: Euler-Maclaurin sum with N=0 ({@link #zetaEm0}). */
    private static final int DYN_EXIT_EM0 = 3;
    /** Exit type: remainder of the forward sum is negligible. */
    private static final int DYN_EXIT_REMAINDER = 4;
    /** Exit type: Euler-Maclaurin tail converged at x = a + k. */
    private static final int DYN_EXIT_EM = 5;
    /** Exit type: Euler-Maclaurin tail forced at the maximum N. */
    private static final int DYN_EXIT_FORCED = 6;
    /** Names of the exit types of the dynamic zeta implementation (indexed by type). */
    private static final String[] DYN_EXIT_NAMES = {
        "single-term", "zero", "em0-asymptotic", "em0", "remainder", "em", "forced",
    };
    /** Method for {@code x^(1-s)} at an Euler-Maclaurin exit: power function. */
    private static final int DYN_POW_DIRECT = 0;
    /** Method for {@code x^(1-s)}: estimate {@code x * x^-s} (tail share below the
     * estimate ratio threshold, or directPow off). */
    private static final int DYN_POW_ESTIMATE = 1;
    /** Method for {@code x^(1-s)}: estimate {@code x * x^-s} as the mantissa product
     * carries (carry rule). */
    private static final int DYN_POW_CARRY = 2;
    /** Method for {@code x^(1-s)}: near the pole {@code 1 + expm1((1-s) ln x)}. */
    private static final int DYN_POW_POLE = 3;
    /** Method for {@code x^(1-s)}: scaled sum, sub-normal {@code x^(1-s)} from the exact
     * square of the half power (split rule). */
    private static final int DYN_POW_SPLIT_SQUARE = 4;
    /** Method for {@code x^(1-s)}: scaled sum, power function of a normal {@code x^(1-s)}. */
    private static final int DYN_POW_SCALED = 5;
    /** Method for {@code x^(1-s)}: split power (sub-normal {@code x^(1-s)} recomputed as
     * {@code x^((1-s)/2) * 2^1022 * x^((1-s)/2)}). */
    private static final int DYN_POW_SPLIT = 6;
    /** Names of the methods for {@code x^(1-s)} (indexed by method). */
    private static final String[] DYN_POW_NAMES = {
        "direct", "estimate", "carry", "pole", "split-square", "scaled", "split",
    };
    /** Method for {@code x^(1-s)} at an Euler-Maclaurin exit (N=0 or N > 0) of the last
     * call to the dynamic zeta implementation; -1 for other exits. Used for testing. */
    private static int dynamicPowMethod;
    /** Exit type of the last call to the dynamic zeta implementation. Used for testing. */
    private static int dynamicExit;
    /** Exit k (the value of N) of the last call to the dynamic zeta implementation.
     * Used for testing. */
    private static int dynamicExitK;
    /** Number of Euler-Maclaurin correction terms evaluated in failed convergence checks
     * in the last call to the dynamic zeta implementation. Used for testing. */
    private static int dynamicWastedTerms;
    /** Term k at which the sum switched to scaling (split power) in the last call to the
     * dynamic zeta implementation; -1 if not scaled. Used for testing. */
    private static int dynamicSwitchK;
    /** Minimum correction term of the last failed convergence check (j <= M+1).
     * Used for testing. */
    private static double dynamicMinTerm;
    /** Number of convergence checks skipped in the last call to the dynamic zeta
     * implementation. Used for testing. */
    private static int dynamicSkipped;
    /** Number of Euler-Maclaurin correction terms used at a bracket exit of the last call
     * to the dynamic zeta implementation; -1 for other exits. Used for testing. */
    private static int dynamicEmTerms;
    /** Share of the result from the tail {@code x^(1-s) * bracket} at a bracket exit of
     * the last call to the dynamic zeta implementation. Used for testing. */
    private static double dynamicTailShare;
    /** Amplification of the ulp error of {@code x^(1-s)} in the result at a bracket exit
     * of the last call to the dynamic zeta implementation: tail share * m(result) / m(p),
     * where m is the mantissa in [1, 2); NaN if the result is sub-normal. Used for testing. */
    private static double dynamicAmp;
    /** The power {@code a^(1-s)} of the last call to {@link #zetaEm0}. Used for testing. */
    private static double forwardEm0P;

    /** Set to true if the last call to the dynamic zeta implementation computed
     * {@code x^(1-s)} near the pole as {@code 1 + expm1(w)}. Used for testing. */
    private static boolean dynamicPole;
    /** Maximum magnitude of {@code w = (1-s) ln x} to compute {@code x^(1-s)} as the
     * double-double {@code 1 + expm1(w)} (as HurwitzZeta). */
    private static final double POLE_W = 0.5;
    /** Bound to skip the logarithm for the test {@code |w| < POLE_W} (as HurwitzZeta):
     * {@code |w| > POLE_W} if {@code (s-1) m > POLE_W / ln 2} where {@code m} is a lower
     * bound on {@code |log2(x)|}; rounded up as a margin. */
    private static final double POLE_SKIP = 0.7214;

    /**
     * Compute {@code x^(1-s)} close to 1 as the double-double {@code 1 + expm1(w)} with
     * {@code w = (1-s) ln x}, if {@code |w| < POLE_W}. Same arithmetic as HurwitzZeta.
     *
     * @param s Argument {@code s}.
     * @param x Argument {@code x}.
     * @param xl Round-off of {@code x} ({@code x + xl} is exact).
     * @return {@code x^(1-s)}, or null if {@code |w| >= POLE_W}
     */
    private static DD polePow(double s, double x, double xl) {
        final double w = (1 - s) * (Math.log(x) + xl / x);
        if (Math.abs(w) < POLE_W) {
            return DD.ofSum(1, Math.expm1(w));
        }
        return null;
    }

    /**
     * Get a lower bound {@code m} on {@code |log2(x)|} for {@code x > 0} (as HurwitzZeta):
     * {@code x in [2^e, 2^(e+1))} gives {@code m = e} if {@code e >= 0}, else {@code -e-1}.
     *
     * @param x Value.
     * @return the bound
     */
    private static int logBound(double x) {
        final int e = Math.getExponent(x);
        return e >= 0 ? e : -e - 1;
    }

    /**
     * Options for the dynamic zeta implementation.
     */
    static final class DynamicContext {
        /** Default options. The direct power for {@code x^(1-s)} is more accurate than
         * {@code x^-s * x} when the term {@code x^(1-s) / (s-1)} dominates (s near 1).
         * Skipping a convergence check that cannot succeed does not change the result; it
         * is off by default as it gave no net speed-up in production (as in HurwitzZeta).
         * The estimate {@code x^-s * x} is used when the sum is at least 3 times the tail
         * (a tail share of the result below 1/4), or the mantissa product of the estimate carries: this saves a power function
         * with no significant change in accuracy. If the sum is scaled a normal
         * {@code x^(1-s)} uses a power function and a sub-normal {@code x^(1-s)} uses the
         * estimate with an exact square of the half power {@code x^(-s/2)}. Near the pole
         * {@code x^(1-s)} is computed as {@code 1 + expm1((1-s) ln x)} when the tail
         * dominates, and in the N=0 evaluation. */
        static final DynamicContext DEFAULT =
            new DynamicContext(16, 16, 0, FORWARD_N, true, true, false, 3, true, true, true);

        /** Maximum number of terms M of the Euler-Maclaurin correction series. */
        private final int m;
        /** Schedule: maximum number of correction terms at k=0. */
        private final int m0;
        /** Schedule: increase in the maximum number of correction terms per step k.
         * The maximum at step k is {@code min(m, m0 + mStep * k)}. */
        private final int mStep;
        /** Maximum N: the Euler-Maclaurin tail is used at x = a + N if not converged. */
        private final int maxN;
        /** Set to true to include the current sum in the convergence threshold of the
         * Euler-Maclaurin correction series. */
        private final boolean useSum;
        /** Set to true to compute {@code x^(1-s)} with a power function; otherwise use
         * {@code x^-s * x}. */
        private final boolean directPow;
        /** Set to true to skip a convergence check that cannot succeed. Uses the minimum
         * correction term of the previous failed check. */
        private final boolean skip;
        /** If directPow is set, use the estimate {@code x^-s * x} for {@code x^(1-s)} when
         * the estimated tail {@code x^(1-s) f} times this ratio is below the sum
         * {@code S_k} (infinity to never use the estimate). A ratio r is equivalent to a tail
         * share of the result below {@code 1 / (1 + r)}. */
        private final double estimateRatio;
        /** If directPow is set and the sum is not scaled, use the estimate
         * {@code x^-s * x} when the mantissa product m(x) * m(x^-s) carries (>= 2). The
         * estimate then has an ulp error no larger than that of {@code x^-s}. */
        private final boolean carry;
        /** If directPow is set and the sum is scaled: compute a normal {@code x^(1-s)}
         * with a power function (even if the tail share is small); otherwise use the
         * estimate {@code x * (x^(-s/2))^2} with an exact square of the half power. */
        private final boolean splitRule;
        /** Compute {@code x^(1-s)} near the pole as the double-double
         * {@code 1 + expm1((1-s) ln x)} if {@code |(1-s) ln x| < POLE_W}: at an unscaled
         * exit when the tail dominates (before the carry rule), and in the N=0 evaluation. */
        private final boolean pole;

        /**
         * @param m Maximum number of correction terms.
         * @param m0 Maximum number of correction terms at k=0.
         * @param mStep Increase in the maximum number of correction terms per step k.
         * @param maxN Maximum N.
         * @param useSum Include the current sum in the convergence threshold.
         * @param directPow Compute {@code x^(1-s)} with a power function.
         */
        DynamicContext(int m, int m0, int mStep, int maxN, boolean useSum, boolean directPow) {
            this(m, m0, mStep, maxN, useSum, directPow, false);
        }

        /**
         * @param m Maximum number of correction terms.
         * @param m0 Maximum number of correction terms at k=0.
         * @param mStep Increase in the maximum number of correction terms per step k.
         * @param maxN Maximum N.
         * @param useSum Include the current sum in the convergence threshold.
         * @param directPow Compute {@code x^(1-s)} with a power function.
         * @param skip Skip a convergence check that cannot succeed.
         */
        DynamicContext(int m, int m0, int mStep, int maxN, boolean useSum, boolean directPow,
                       boolean skip) {
            this(m, m0, mStep, maxN, useSum, directPow, skip, 0);
        }

        /**
         * @param m Maximum number of correction terms.
         * @param m0 Maximum number of correction terms at k=0.
         * @param mStep Increase in the maximum number of correction terms per step k.
         * @param maxN Maximum N.
         * @param useSum Include the current sum in the convergence threshold.
         * @param directPow Compute {@code x^(1-s)} with a power function.
         * @param skip Skip a convergence check that cannot succeed.
         * @param estimateRatio Minimum ratio of the sum to the tail to use the estimate {@code x^-s * x}.
         */
        DynamicContext(int m, int m0, int mStep, int maxN, boolean useSum, boolean directPow,
                       boolean skip, double estimateRatio) {
            this(m, m0, mStep, maxN, useSum, directPow, skip, Double.POSITIVE_INFINITY, false, false, false);
        }

        /**
         * @param m Maximum number of correction terms.
         * @param m0 Maximum number of correction terms at k=0.
         * @param mStep Increase in the maximum number of correction terms per step k.
         * @param maxN Maximum N.
         * @param useSum Include the current sum in the convergence threshold.
         * @param directPow Compute {@code x^(1-s)} with a power function.
         * @param skip Skip a convergence check that cannot succeed.
         * @param estimateRatio Minimum ratio of the sum to the tail to use the estimate {@code x^-s * x}.
         * @param carry Use the estimate {@code x^-s * x} if the mantissa product carries.
         * @param splitRule Exit rule for a scaled sum.
         * @param pole Compute {@code x^(1-s)} near the pole as {@code 1 + expm1((1-s) ln x)}.
         */
        DynamicContext(int m, int m0, int mStep, int maxN, boolean useSum, boolean directPow,
                       boolean skip, double estimateRatio, boolean carry, boolean splitRule,
                       boolean pole) {
            this.pole = pole;
            this.carry = carry;
            this.splitRule = splitRule;
            this.estimateRatio = estimateRatio;
            this.skip = skip;
            this.m = m;
            this.m0 = m0;
            this.mStep = mStep;
            this.maxN = maxN;
            this.useSum = useSum;
            this.directPow = directPow;
        }

        /**
         * @param terms Maximum number of correction terms.
         * @return a new instance
         */
        DynamicContext withM(int terms) {
            return new DynamicContext(terms, terms, 0, maxN, useSum, directPow, skip, estimateRatio, carry, splitRule, pole);
        }

        /**
         * Set the schedule for the maximum number of correction terms at step k:
         * {@code min(m, m0 + step * k)}.
         *
         * @param start Maximum number of correction terms at k=0.
         * @param step Increase per step k.
         * @return a new instance
         */
        DynamicContext withSchedule(int start, int step) {
            return new DynamicContext(m, start, step, maxN, useSum, directPow, skip, estimateRatio, carry, splitRule, pole);
        }

        /**
         * @param k Step k.
         * @return the maximum number of correction terms at step k
         */
        int mk(int k) {
            return (int) Math.min(m, m0 + (long) mStep * k);
        }

        /**
         * @param n Maximum N.
         * @return a new instance
         */
        DynamicContext withMaxN(int n) {
            return new DynamicContext(m, m0, mStep, n, useSum, directPow, skip, estimateRatio, carry, splitRule, pole);
        }

        /**
         * @param use Include the current sum in the convergence threshold.
         * @return a new instance
         */
        DynamicContext withUseSum(boolean use) {
            return new DynamicContext(m, m0, mStep, maxN, use, directPow, skip, estimateRatio, carry, splitRule, pole);
        }

        /**
         * @param direct Compute {@code x^(1-s)} with a power function.
         * @return a new instance
         */
        DynamicContext withDirectPow(boolean direct) {
            return new DynamicContext(m, m0, mStep, maxN, useSum, direct, skip, estimateRatio, carry, splitRule, pole);
        }

        /**
         * @param use Skip a convergence check that cannot succeed.
         * @return a new instance
         */
        DynamicContext withSkip(boolean use) {
            return new DynamicContext(m, m0, mStep, maxN, useSum, directPow, use, estimateRatio, carry, splitRule, pole);
        }

        /**
         * @param ratio Minimum ratio of the sum to the tail to use the estimate
         * {@code x^-s * x} (infinity to never use the estimate).
         * @return a new instance
         */
        DynamicContext withEstimateRatio(double ratio) {
            return new DynamicContext(m, m0, mStep, maxN, useSum, directPow, skip, ratio, carry, splitRule, pole);
        }

        /**
         * @param use Use the estimate {@code x^-s * x} if the mantissa product carries.
         * @return a new instance
         */
        DynamicContext withCarry(boolean use) {
            return new DynamicContext(m, m0, mStep, maxN, useSum, directPow, skip, estimateRatio, use, splitRule, pole);
        }

        /**
         * @param use Compute {@code x^(1-s)} near the pole as {@code 1 + expm1((1-s) ln x)}.
         * @return a new instance
         */
        DynamicContext withPole(boolean use) {
            return new DynamicContext(m, m0, mStep, maxN, useSum, directPow, skip, estimateRatio, carry, splitRule, use);
        }

        /**
         * @param use Use the exit rule for a scaled sum.
         * @return a new instance
         */
        DynamicContext withSplitRule(boolean use) {
            return new DynamicContext(m, m0, mStep, maxN, useSum, directPow, skip, estimateRatio, carry, use, pole);
        }

        /**
         * Create a context from a specification: {@code default}, or comma-separated
         * {@code key=value} options applied to {@link #DEFAULT}. Keys: {@code m},
         * {@code maxN}, {@code schedule} ({@code m0:step}), {@code useSum},
         * {@code directPow}, {@code skip}, {@code ratio} (estimate ratio), {@code carry},
         * {@code splitRule}, {@code pole}. Example: {@code carry=false,m=8}.
         *
         * @param spec Specification.
         * @return the context
         */
        static DynamicContext parse(String spec) {
            DynamicContext dc = DEFAULT;
            if ("default".equals(spec)) {
                return dc;
            }
            for (final String option : spec.split(",")) {
                final String[] kv = option.split("=");
                Assertions.assertEquals(2, kv.length, () -> "Invalid option: " + option);
                final String key = kv[0].trim();
                final String v = kv[1].trim();
                switch (key) {
                case "m":
                    dc = dc.withM(Integer.parseInt(v));
                    break;
                case "maxN":
                    dc = dc.withMaxN(Integer.parseInt(v));
                    break;
                case "schedule":
                    final String[] p = v.split(":");
                    dc = dc.withSchedule(Integer.parseInt(p[0]), Integer.parseInt(p[1]));
                    break;
                case "useSum":
                    dc = dc.withUseSum(Boolean.parseBoolean(v));
                    break;
                case "directPow":
                    dc = dc.withDirectPow(Boolean.parseBoolean(v));
                    break;
                case "skip":
                    dc = dc.withSkip(Boolean.parseBoolean(v));
                    break;
                case "ratio":
                    dc = dc.withEstimateRatio(Double.parseDouble(v));
                    break;
                case "carry":
                    dc = dc.withCarry(Boolean.parseBoolean(v));
                    break;
                case "splitRule":
                    dc = dc.withSplitRule(Boolean.parseBoolean(v));
                    break;
                case "pole":
                    dc = dc.withPole(Boolean.parseBoolean(v));
                    break;
                default:
                    Assertions.fail("Unknown option: " + key);
                }
            }
            return dc;
        }

        @Override
        public String toString() {
            return (skip ? "skip " : "") +
                (m0 == m && mStep == 0 ? "M=" + m : "M=min(" + m + "," + m0 + "+" + mStep + "k)") +
                " maxN=" + maxN + (useSum ? "" : " (tail only)") +
                (directPow ? "" : " (x^-s * x)") +
                (directPow && estimateRatio < Double.POSITIVE_INFINITY ? " (x^-s * x if tail*" + estimateRatio + "<sum)" : "") +
                (directPow && carry ? " (carry)" : "") +
                (directPow && splitRule ? " (split rule)" : "") +
                (pole ? " (pole)" : "");
        }
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)} using a forward
     * summation of the series with a dynamic choice of N for the Euler-Maclaurin tail.
     *
     * <p>At each {@code k} with {@code x = a + k} the sum is:
     *
     * <pre>
     * zeta(s, a) = S_k + x^(1-s) * [1 / (s-1) + 1 / (2x) + sum_{j>=1} c_j]
     * S_k = sum_{i<k} (a+i)^-s
     * c_j = B_2j / (2j)! * (s)_(2j-1) * x^-2j
     * </pre>
     *
     * <p>The bracket does not require a power function. The convergence check uses the
     * estimate {@code x^(1-s) = t_k * x} where {@code t_k = x^-s} is the next term of the
     * forward sum. The correction series is checked for convergence within M terms
     * relative to the total {@code S_k + x^(1-s) / (s-1)}:
     * {@code c_j < 2^-56 * (1/(s-1) + S_k / x^(1-s))}. If it converges the result is
     * returned using {@code x^(1-s)} computed with a power function (option directPow),
     * or the estimate {@code t_k * x}.
     * Otherwise {@code t_k} is added to the sum and the forward sum remainder bound is
     * checked. At {@code k = maxN} the tail is used without a convergence requirement.
     *
     * <p>For {@code a > 2} the case {@code k = 0} uses {@link #zetaEm0}.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     *
     * <p>Comparison with production ({@link HurwitzZeta}, the default context): production
     * has no zero check on the split power {@code t}. It is not reachable: for
     * {@code a <= 2} and {@code s < 350} the power is above {@code 2^-350}, and for
     * {@code a > 2} a power below {@code 2^-2097} is detected by the zero test of
     * {@code zetaEm0}.
     *
     * @param s Argument {@code s > 1}
     * @param a Argument {@code a > 0}
     * @param dc Options.
     * @return zeta(s, a)
     */
    static double zetaDynamic(double s, double a, DynamicContext dc) {
        forwardPowCount = 0;
        forwardEm0Terms = 0;
        dynamicPole = false;
        dynamicWastedTerms = 0;
        dynamicSwitchK = -1;
        dynamicExitK = 0;
        dynamicEmTerms = -1;
        dynamicSkipped = 0;
        dynamicTailShare = Double.NaN;
        dynamicAmp = Double.NaN;
        dynamicPowMethod = -1;
        final int m = Math.min(Math.max(0, dc.m), F.length - 1);

        // k = 0 for a > 2: Euler-Maclaurin sum with N=0 (S_0 = 0).
        // This handles a zero result and very large a.
        // firstEmK is the first k at which the Euler-Maclaurin tail is tried in the
        // forward summation: k = 0 is skipped if already tested here.
        final int firstEmK = a > 2 ? 1 : 0;
        if (firstEmK == 1) {
            final double z = zetaEm0(s, a, Math.max(0, dc.mk(0)), true, dc.pole);
            if (!Double.isNaN(z)) {
                dynamicExit = forwardExitK == -3 ? DYN_EXIT_ZERO :
                    forwardExitK == -2 ? DYN_EXIT_EM0_ASYMPTOTIC : DYN_EXIT_EM0;
                if (dynamicExit != DYN_EXIT_ZERO) {
                    dynamicPowMethod = dynamicPole ? DYN_POW_POLE :
                        forwardEm0P < SCALED_SUM_THRESHOLD ? DYN_POW_SPLIT : DYN_POW_DIRECT;
                    // forwardEm0Terms is the first term below the threshold
                    dynamicEmTerms = forwardEm0Terms - 1;
                    dynamicTailShare = 1;
                    dynamicAmp = z < Double.MIN_NORMAL ? Double.NaN : mantissa(z) / mantissa(forwardEm0P);
                }
                return z;
            }
            dynamicWastedTerms = forwardEm0Terms;
        }
        // Skip test: lower bound for the minimum correction term at x of the last failed check.
        // Requires a constant maximum number of terms.
        final boolean skip = dc.skip && dc.mStep == 0 && dc.m0 == dc.m;
        double minTerm = firstEmK == 1 ? dynamicMinTerm : Double.NaN;
        double minX = a;

        // First term
        double t = HurwitzZeta.safePow(a, -s);
        forwardPowCount = 1;
        dynamicExit = DYN_EXIT_SINGLE_TERM;
        if (t >= LARGE_T0 || s >= SINGLE_TERM_S) {
            return t;
        }

        // Here a < ~2^66 (zetaEm0 converges for larger a) so a + k is safe in DD.
        final int maxN = Math.max(0, dc.maxN);
        final double rs1 = 1 / (s - 1);
        final PowOperator pow = DD.ofSum(a, maxN).lo() == 0 ?
            Context::stdPow :
            Context::extPowxpn;

        boolean scaled = false;
        // Half power of a split power term: t = ht * 2^1022 * ht
        double ht = Double.NaN;
        if (t < SCALED_SUM_THRESHOLD) {
            ht = pow.apply(a, 0, -s * 0.5);
            forwardPowCount++;
            t = ht * UPSCALE_1022 * ht;
            if (t == 0) {
                dynamicExit = DYN_EXIT_ZERO;
                return 0;
            }
            scaled = true;
            dynamicSwitchK = 0;
        }

        // Running sum as a normalised double-double (s0, s1) using a fast-two-sum:
        // the same result as DD.add(double). Requires decreasing terms: valid for the
        // default context (a < ~100 in the loop). Contexts with a small M at k=0 can
        // enter the loop with very large a where t_1 may round above t_0.
        double s0 = 0;
        double s1 = 0;
        for (int k = 0;; k++) {
            if (k != 0) {
                // t_k = (a+k)^-s
                if (scaled) {
                    ht = pow.apply(a, k, -s * 0.5);
                    forwardPowCount++;
                    t = ht * UPSCALE_1022 * ht;
                } else {
                    t = pow.apply(a, k, -s);
                    forwardPowCount++;
                    if (t < SCALED_SUM_THRESHOLD) {
                        s0 *= UPSCALE_1022;
                        s1 *= UPSCALE_1022;
                        ht = pow.apply(a, k, -s * 0.5);
                        forwardPowCount++;
                        t = ht * UPSCALE_1022 * ht;
                        scaled = true;
                        dynamicSwitchK = k;
                    }
                }
            }
            // Euler-Maclaurin tail at x = a + k (k = 0 already tested if a > 2)
            if (k >= firstEmK) {
                final boolean force = k >= maxN;
                final DD x = DD.ofSum(a, k);
                // x^(1-s), scaled if the sum is scaled.
                // The estimate (a + k) * t is used for convergence and to detect a
                // sub-normal x^(1-s) (as HurwitzZeta). The double-double product is the
                // value of x^(1-s) if not using directPow.
                final double pxe = x.hi() * t;
                DD px = x.multiply(t);
                final double extra = dc.useSum ? s0 / pxe : 0;
                // Skip a check that cannot succeed. The terms c_j = F_j (s)_(2j-1) x^-2j are
                // unimodal in j. All terms j <= M+1 at the previous x were >= minTerm and
                // scale by (x0/x)^(2j) >= (x0/x)^(2(M+1)).
                boolean skipCheck = false;
                if (skip && !force && minTerm == minTerm) {
                    double r = minX / x.hi();
                    r *= r;
                    double rn = 1;
                    for (int e = m + 1; e != 0; e >>>= 1) {
                        if ((e & 1) != 0) {
                            rn *= r;
                        }
                        r *= r;
                    }
                    final double bound = minTerm * rn;
                    final double stop = EM0_CONVERGED * (1 / (s - 1) + extra);
                    // Margin for rounding in the evaluation of the terms
                    if (bound > stop * (1 + 0x1.0p-30)) {
                        skipCheck = true;
                        dynamicSkipped++;
                        minTerm = bound;
                        minX = x.hi();
                    }
                }
                final DD f = skipCheck ? null :
                    emBracket(s, x, extra, force ? m : Math.max(0, dc.mk(k)), force);
                if (f == null && !skipCheck) {
                    minTerm = dynamicMinTerm;
                    minX = x.hi();
                }
                if (f != null) {
                    // Estimated tail share of the result
                    final double tailEst = pxe * f.hi();
                    boolean direct = dc.directPow && !(tailEst * dc.estimateRatio < s0);
                    dynamicPowMethod = DYN_POW_ESTIMATE;
                    DD pd;
                    if (dc.directPow && scaled && dc.splitRule) {
                        if (pxe < SCALED_SUM_THRESHOLD * UPSCALE_1022) {
                            // Sub-normal x^(1-s): x * (x^(-s/2))^2 with an exact square
                            final double h = ht * 0x1.0p511;
                            px = x.multiply(DD.ofProduct(h, h));
                            direct = false;
                            dynamicPowMethod = DYN_POW_SPLIT_SQUARE;
                        } else {
                            // Normal x^(1-s): a power function is within its 1 ulp spec
                            direct = true;
                        }
                    } else if (direct && !scaled && dc.pole &&
                        (s - 1) * logBound(x.hi()) <= POLE_SKIP &&
                        (pd = polePow(s, x.hi(), x.lo())) != null) {
                        // Near the pole when the tail dominates: x^(1-s) = 1 + expm1(w)
                        // in double-double precision (as HurwitzZeta). Before the carry rule.
                        px = pd;
                        direct = false;
                        dynamicPole = true;
                        dynamicPowMethod = DYN_POW_POLE;
                    } else if (direct && !scaled && dc.carry &&
                        Math.getExponent(pxe) > Math.getExponent(x.hi()) + Math.getExponent(t)) {
                        // m(x) * m(t) >= 2: the estimate ulp error is <= that of t
                        direct = false;
                        dynamicPowMethod = DYN_POW_CARRY;
                    }
                    if (direct) {
                        // Note: s < 350 so no requirement for safePow
                        if (scaled && pxe < SCALED_SUM_THRESHOLD * UPSCALE_1022) {
                            // Sub-normal x^(1-s)
                            px = DD.of(scaledPow(pow, a, k, 1 - s));
                            dynamicPowMethod = DYN_POW_SPLIT;
                        } else if (scaled) {
                            px = DD.of(UPSCALE_1022 * pow.apply(a, k, 1 - s));
                            forwardPowCount++;
                            dynamicPowMethod = DYN_POW_SCALED;
                        } else {
                            px = DD.of(pow.apply(a, k, 1 - s));
                            forwardPowCount++;
                            dynamicPowMethod = DYN_POW_DIRECT;
                        }
                    }
                    dynamicExit = force ? DYN_EXIT_FORCED : DYN_EXIT_EM;
                    dynamicExitK = k;
                    // Diagnostics (in the scaled frame if scaled)
                    final DD sum = DD.ofSum(s0, s1);
                    final DD tail = px.multiply(f);
                    final double r = sum.add(tail).hi();
                    dynamicTailShare = tail.hi() / r;
                    dynamicAmp = !scaled && r < Double.MIN_NORMAL || scaled && r < 1 ? Double.NaN :
                        dynamicTailShare * mantissa(r) / mantissa(px.hi());
                    if (scaled) {
                        // Scaled result is above 2^-53: the double-double product is exact.
                        return sum.add(px.multiply(f)).hi() * Double.MIN_NORMAL;
                    }
                    if (sum.hi() + px.hi() * f.hi() < DD_PRODUCT_THRESHOLD) {
                        // Avoid a sub-normal low part
                        return sum.multiply(UPSCALE_106).add(px.multiply(UPSCALE_106).multiply(f))
                            .hi() * DOWNSCALE_106;
                    }
                    return sum.add(px.multiply(f)).hi();
                }
            }
            // (s0, s1) += t
            final double q = s0 + t;
            final double e = fastTwoSumLow(s0, t, q) + s1;
            s0 = q + e;
            s1 = fastTwoSumLow(q, e, s0);
            // Remainder bound: sum_{j>k} (a+j)^-s <= t_k * (1 + (a+k+1) / (s-1))
            if (t * (1 + (a + k + 1) * rs1) < FORWARD_CONVERGED * s0) {
                dynamicExit = DYN_EXIT_REMAINDER;
                dynamicExitK = k + 1;
                return scaled ? s0 * Double.MIN_NORMAL : s0;
            }
        }
    }

    /**
     * Compute the round-off of the sum of two numbers {@code a} and {@code b} using
     * Dekker's two-sum algorithm. The values are required to be ordered by magnitude:
     * {@code |a| >= |b|}.
     *
     * @param a First part of sum.
     * @param b Second part of sum.
     * @param x Sum.
     * @return the sum round-off
     */
    private static double fastTwoSumLow(double a, double b, double x) {
        return b - (x - a);
    }

    /**
     * Get the mantissa of a normal number in [1, 2).
     *
     * @param v Value
     * @return the mantissa
     */
    private static double mantissa(double v) {
        return Math.scalb(v, -Math.getExponent(v));
    }

    /**
     * Compute the bracket of the Euler-Maclaurin tail at {@code x}:
     *
     * <pre>
     * 1 / (s-1) + 1 / (2x) + sum_{j>=1} c_j
     * c_j = B_2j / (2j)! * (s)_(2j-1) * x^-2j
     * </pre>
     *
     * <p>The series must converge within {@code m} terms: {@code |c_j| < 2^-56 *
     * (1/(s-1) + extra)}. The terms {@code 1/(s-1)}, {@code 1/(2x)} and {@code c_1} are
     * summed in double-double precision; the remaining terms in double precision.
     *
     * @param s Argument {@code s > 1} with {@code s < 2^53}
     * @param x Argument {@code x > 0} with {@code x < ~2^66}
     * @param extra Extra magnitude of the total relative to {@code x^(1-s)}.
     * @param m Maximum number of correction terms.
     * @param force If true return the series truncated before the smallest term (or
     * at m terms) if it does not converge.
     * @return the bracket, or null if the series did not converge (the minimum
     * correction term evaluated is stored in {@code dynamicMinTerm})
     */
    private static DD emBracket(double s, DD x, double extra, int m, boolean force) {
        final double xd = x.hi();
        final double x2 = xd * xd;
        final double stop = EM0_CONVERGED * (1 / (s - 1) + extra);
        double g = s / x2;
        final double c1 = Math.abs(F[0] * g);
        double previous = Double.POSITIVE_INFINITY;
        double sum = 0;
        int j = 1;
        for (;; j++) {
            final double c = Math.abs(F[j - 1] * g);
            if (c < stop) {
                break;
            }
            if (j > m || c >= previous) {
                if (!force) {
                    dynamicWastedTerms += j;
                    dynamicMinTerm = Math.min(previous, c);
                    return null;
                }
                // Truncate: terms 1 to j-1
                break;
            }
            if (j >= 2) {
                sum += F[j - 1] * g;
            }
            previous = c;
            g *= (s + 2 * j - 1) * (s + 2 * j) / x2;
        }
        dynamicEmTerms = j - 1;
        // Avoid double-double division: s - 1 is exact
        final DD rx = reciprocal(x);
        DD f = DD.fromQuotient(1, s - 1).add(rx.multiply(0.5));
        // c_1 is included unless negligible (or truncated: j == 1 and c_1 >= stop)
        if (j > 1 || c1 < stop && c1 >= stop * 0x1p-50) {
            f = f.add(rx.square().multiply(DD.fromQuotient(s, 12))).add(sum);
        }
        return f;
    }

    /**
     * Compute the reciprocal of {@code x = xh + xl} where {@code |xl| <= ulp(xh) / 2}.
     *
     * <p>Uses {@code 1 / (xh + xl) = (1 / xh) * (1 - xl / xh + ...)}: the quotient
     * {@code 1 / xh} in double-double precision with a first order correction for the
     * low part. The omitted terms are below {@code 2^-106} relative. This avoids a
     * double-double division.
     *
     * @param x Value
     * @return 1 / x
     */
    private static DD reciprocal(DD x) {
        final double xh = x.hi();
        final double xl = x.lo();
        final DD r = DD.fromQuotient(1, xh);
        if (xl == 0) {
            return r;
        }
        return DD.ofSum(r.hi(), r.lo() - r.hi() * (xl / xh));
    }

    /**
     * Compare the forward summation zeta implementation with the test implementation
     * using the default context on reference data with {@code a > 0}.
     *
     * <p>Reports the error statistics, the number of power function evaluations,
     * and a histogram of the exit point of the series sum.
     *
     * @param filename Reference data file
     */
    @ParameterizedTest
    @ValueSource(strings = {
        "hzeta_2p-1020.csv", "hzeta_2p-1021.csv", "hzeta_2p-1022.csv", "hzeta_2p-1023.csv",
        "hzeta_2p-1049.csv", "hzeta_2p-1065.csv", "hzeta_2p-1075.csv",
        "hzeta_domain_2p-1022.csv", "hzeta_domain_2p-1075.csv", "hzeta_rs_domain_a0_1m2p-53_2p108_2p-1075.csv",
        "hzeta_is_2p-1075.csv", "hzeta_is2_11_a1_1.csv", "hzeta_is2_11_a40_41.csv",
        "hzeta_s1_4_a0_1.csv", "hzeta_s1_4_a1_8.csv", "hzeta_s1_4_a1e-16_1e-14.csv",
        "hzeta_s1_4_a8_32.csv", "hzeta_s1_4_a32_2147483648.csv",
        "hzeta_s1_19_a2147483648_10000000000000000.csv", "hzeta_s4_32_a1_8.csv",
        "hzeta_s9_1075_tail.csv", "hzeta_s9_1837_tail.csv", "hzeta_s15_1128_tail.csv",
        "hzeta_s20_1024_ap0.1_subnormal1073.csv", "hzeta_s20_1024_ap1_subnormal1040.csv",
        "hzeta_s20_1024_ap1_subnormal1053.csv", "hzeta_s20_1024_ap9_subnormal1023.csv",
        "hzeta_s32_1024_ap0.1_subnormal1073.csv", "hzeta_s32_1024_ap1_subnormal1040.csv",
        "hzeta_s32_1024_ap1_subnormal1053.csv", "hzeta_s32_1024_ap9_subnormal1023.csv",
    })
    @Disabled("Used to compare the forward summation zeta implementation")
    void testZetaForward(String filename) {
        final TestUtils.ErrorStatistics oldAll = new TestUtils.ErrorStatistics();
        final TestUtils.ErrorStatistics newAll = new TestUtils.ErrorStatistics();
        final TestUtils.ErrorStatistics oldSub = new TestUtils.ErrorStatistics();
        final TestUtils.ErrorStatistics newSub = new TestUtils.ErrorStatistics();
        // Exit histogram: index 0 = asymptotic/trap (k=0, -2); 1..N-1 = k; N = I and T
        final int[] exit = new int[FORWARD_N + 1];
        long pows = 0;
        int n = 0;
        int differ = 0;
        int nSub = 0;
        double worstNew = 0;
        String worstCase = "";
        try (DataReader in = new DataReader(filename)) {
            while (in.next()) {
                final double s = in.getDouble(0);
                final double a = in.getDouble(1);
                final BigDecimal expected = in.getBigDecimal(2);
                if (!(a > 0 && s > 1)) {
                    continue;
                }
                final double z0 = zeta(s, a, Context.DOUBLE);
                final double z1 = zetaForward(s, a);
                final double e0 = TestUtils.assertEquals(expected, z0, -Double.MAX_VALUE, null, () -> "");
                final double e1 = TestUtils.assertEquals(expected, z1, -Double.MAX_VALUE, null, () -> "");
                n++;
                differ += z0 == z1 ? 0 : 1;
                oldAll.add(e0);
                newAll.add(e1);
                if (expected.doubleValue() < Double.MIN_NORMAL) {
                    nSub++;
                    oldSub.add(e0);
                    newSub.add(e1);
                }
                if (Math.abs(e1) > worstNew) {
                    worstNew = Math.abs(e1);
                    worstCase = String.format("s=%s, a=%s (old %.3f)", s, a, e0);
                }
                pows += forwardPowCount;
                exit[forwardExitK == -1 ? FORWARD_N : Math.max(forwardExitK, 0)]++;
            }
        } catch (final IOException ex) {
            Assertions.fail("Failed to load data: " + filename, ex);
        }
        report("%s: n=%d differ=%d sub-normal=%d mean pow=%.2f%n", filename, n, differ, nSub,
            (double) pows / n);
        report("  old: max=%.3f rms=%.4f | sub-normal max=%.3f rms=%.4f%n",
            oldAll.getMaxAbs(), oldAll.getRMS(), oldSub.getMaxAbs(), oldSub.getRMS());
        report("  new: max=%.3f rms=%.4f | sub-normal max=%.3f rms=%.4f | worst %s%n",
            newAll.getMaxAbs(), newAll.getRMS(), newSub.getMaxAbs(), newSub.getRMS(), worstCase);
        report("  exit k (0=trap/asymptotic/N=0, %d=I+T): %s%n", FORWARD_N, Arrays.toString(exit));
    }

    /**
     * Compare the forward summation zeta implementation using the Euler-Maclaurin sum
     * with N=0 for different maximum terms M on reference data with {@code a > 0}.
     * The baseline is M=0 (disabled).
     *
     * <p>Reports for each M: the fraction of rows using N=0 (including the asymptotic
     * approximation and the zero result), the mean number of power
     * function evaluations, the mean number of correction terms evaluated on rows that
     * did not use N=0 (wasted), and the error statistics.
     *
     * @param filename Reference data file
     */
    @ParameterizedTest
    @ValueSource(strings = {
        "hzeta_2p-1020.csv", "hzeta_2p-1021.csv", "hzeta_2p-1022.csv", "hzeta_2p-1023.csv",
        "hzeta_2p-1049.csv", "hzeta_2p-1065.csv", "hzeta_2p-1075.csv",
        "hzeta_domain_2p-1022.csv", "hzeta_domain_2p-1075.csv", "hzeta_rs_domain_a0_1m2p-53_2p108_2p-1075.csv",
        "hzeta_is_2p-1075.csv", "hzeta_is2_11_a1_1.csv", "hzeta_is2_11_a40_41.csv",
        "hzeta_s1_4_a0_1.csv", "hzeta_s1_4_a1_8.csv", "hzeta_s1_4_a1e-16_1e-14.csv",
        "hzeta_s1_4_a8_32.csv", "hzeta_s1_4_a32_2147483648.csv",
        "hzeta_s1_19_a2147483648_10000000000000000.csv", "hzeta_s4_32_a1_8.csv",
        "hzeta_s9_1075_tail.csv", "hzeta_s9_1837_tail.csv", "hzeta_s15_1128_tail.csv",
        "hzeta_s20_1024_ap0.1_subnormal1073.csv", "hzeta_s20_1024_ap1_subnormal1040.csv",
        "hzeta_s20_1024_ap1_subnormal1053.csv", "hzeta_s20_1024_ap9_subnormal1023.csv",
        "hzeta_s32_1024_ap0.1_subnormal1073.csv", "hzeta_s32_1024_ap1_subnormal1040.csv",
        "hzeta_s32_1024_ap1_subnormal1053.csv", "hzeta_s32_1024_ap9_subnormal1023.csv",
    })
    @Disabled("Used to compare the Euler-Maclaurin sum with N=0 in the forward summation zeta implementation")
    void testZetaForwardEm0(String filename) {
        final ForwardContext[] contexts = {
            ForwardContext.NO_EM0,
            ForwardContext.DEFAULT.withM(8),
            ForwardContext.DEFAULT.withM(12),
            ForwardContext.DEFAULT.withM(16),
            ForwardContext.DEFAULT.withM(20),
            ForwardContext.DEFAULT.withM(25),
            ForwardContext.DEFAULT.withM(16).withDivergenceExit(false),
        };
        final int nc = contexts.length;
        final TestUtils.ErrorStatistics[] all = new TestUtils.ErrorStatistics[nc];
        final TestUtils.ErrorStatistics[] sub = new TestUtils.ErrorStatistics[nc];
        final long[] pows = new long[nc];
        final long[] em0 = new long[nc];
        final long[] wasted = new long[nc];
        final String[] worst = new String[nc];
        final double[] worstE = new double[nc];
        for (int i = 0; i < nc; i++) {
            all[i] = new TestUtils.ErrorStatistics();
            sub[i] = new TestUtils.ErrorStatistics();
        }
        int n = 0;
        try (DataReader in = new DataReader(filename)) {
            while (in.next()) {
                final double s = in.getDouble(0);
                final double a = in.getDouble(1);
                final BigDecimal expected = in.getBigDecimal(2);
                if (!(a > 0 && s > 1)) {
                    continue;
                }
                n++;
                final boolean isSub = expected.doubleValue() < Double.MIN_NORMAL;
                for (int i = 0; i < nc; i++) {
                    final double z = zetaForward(s, a, contexts[i]);
                    final double e = TestUtils.assertEquals(expected, z, -Double.MAX_VALUE, null, () -> "");
                    all[i].add(e);
                    if (isSub) {
                        sub[i].add(e);
                    }
                    if (Math.abs(e) > worstE[i]) {
                        worstE[i] = Math.abs(e);
                        worst[i] = String.format("s=%s, a=%s", s, a);
                    }
                    pows[i] += forwardPowCount;
                    if (forwardExitK <= -2) {
                        // Euler-Maclaurin N=0 (with or without corrections) or zero
                        em0[i]++;
                    } else {
                        wasted[i] += forwardEm0Terms;
                    }
                }
            }
        } catch (final IOException ex) {
            Assertions.fail("Failed to load data: " + filename, ex);
        }
        report("%s: n=%d%n", filename, n);
        for (int i = 0; i < nc; i++) {
            report("  %-28s N=0 %5.1f%% pow %5.2f wasted terms %5.2f | max %.3f rms %.4f | sub-normal max %.3f | worst %s%n",
                contexts[i], 100.0 * em0[i] / n, (double) pows[i] / n,
                n == em0[i] ? 0.0 : (double) wasted[i] / (n - em0[i]),
                all[i].getMaxAbs(), all[i].getRMS(), sub[i].getMaxAbs(), worst[i]);
        }
    }

    /**
     * Record the decisions and error of the dynamic zeta implementation for each row of a
     * reference file. Used to plot the behaviour of the function over the domain.
     *
     * <p>No assertions are made: the accuracy of the production implementation is tested
     * against the reference data elsewhere, and the default context matches the production
     * implementation. Output: {@code target/zeta_dynamic_<context>_<file>.csv} with a header
     * row and the columns:
     *
     * <ul>
     * <li>{@code s, a, z}: arguments and result
     * <li>{@code ulp_error}: signed error relative to the reference (0 if the result is the
     * double closest to the reference)
     * <li>{@code exit}: exit type (see {@link #DYN_EXIT_NAMES}, listed in the header)
     * <li>{@code k}: exit k (N) for the remainder and Euler-Maclaurin exits; else 0
     * <li>{@code pows}: number of power function calls
     * <li>{@code em_terms}: correction terms used at an Euler-Maclaurin exit; else -1
     * <li>{@code wasted}: correction terms evaluated in failed convergence checks
     * <li>{@code switch_k}: term k at which the sum switched to scaling; else -1
     * <li>{@code pole}: 1 if {@code x^(1-s)} was computed as {@code 1 + expm1(w)}
     * <li>{@code pow_method}: method for {@code x^(1-s)} at an Euler-Maclaurin exit (see
     * {@link #DYN_POW_NAMES}, listed in the header); else -1
     * <li>{@code tail_share}: share of the result from the tail at an Euler-Maclaurin exit
     * <li>{@code amp}: amplification of the ulp error of {@code x^(1-s)} in the result at an
     * Euler-Maclaurin exit (tail share * m(result) / m(x^(1-s)))
     * <li>{@code prod}: 1 if the result is bitwise equal to the production implementation
     * ({@link HurwitzZeta#zetaImp(double, double)})
     * </ul>
     *
     * @param context Context specification (see {@link DynamicContext#parse(String)}).
     * @param filename Reference data filename.
     * @throws IOException if an I/O error occurs
     */
    @ParameterizedTest
    @CsvSource({
        // Domain samples (a >= 1)
        "default, hzeta_domain_2p-1022.csv",
        "default, hzeta_domain_2p-1075.csv",
        "default, hzeta_rs_domain_a1_2p53_2p-1075.csv",
        "default, hzeta_rs_domain_sm1_a1_2p53_2p-1075.csv",
        "default, hzeta_rs_domain_am1_a1_2p53_2p-1075.csv",
        "default, hzeta_rs_domain_sm1_am1_a1_2p53_2p-1075.csv",
        "default, hzeta_rs_domain_a2p53_max_2p-1075.csv",
        "default, hzeta_rs_domain_sm1_a2p53_max_2p-1075.csv",
        // Domain samples (a < 1)
        "default, hzeta_rs_domain_a0_1m2p-53_2p108_2p-1075.csv",
        "default, hzeta_rs_domain_sm1_a0_1m2p-53_2p108_2p-1075.csv",
        "default, hzeta_rs_domain_1ma_a0_1m2p-53_2p108_2p-1075.csv",
        "default, hzeta_rs_domain_sm1_1ma_a0_1m2p-53_2p108_2p-1075.csv",
        "default, hzeta_rs_domain_sm1_1ma_s1p2p-52_1p2p-44_a2p-1_1m2p-53_2p108_2p-1075.csv",
    })
    @Disabled("Used to record the decisions of the dynamic N zeta implementation")
    void testDataZetaDynamic(String context, String filename) throws IOException {
        final DynamicContext dc = DynamicContext.parse(context);
        final String token = context.replace('=', '-').replace(',', '_').replace(':', '-');
        final String name = String.format("zeta_dynamic_%s_%s", token, filename);
        final int nExit = DYN_EXIT_NAMES.length;
        final int nPow = DYN_POW_NAMES.length;
        final TestUtils.ErrorStatistics[] exitStats = new TestUtils.ErrorStatistics[nExit];
        final long[] exitPows = new long[nExit];
        final long[] powMethods = new long[nPow];
        for (int i = 0; i < nExit; i++) {
            exitStats[i] = new TestUtils.ErrorStatistics();
        }
        final TestUtils.ErrorStatistics all = new TestUtils.ErrorStatistics();
        int n = 0;
        int prod = 0;
        try (DataReader in = new DataReader(filename);
             PrintStream out = getPrintStream(name)) {
            out.printf("# Source: %s%n", filename);
            out.printf("# Context: %s (%s)%n", context, dc);
            out.printf("# exit: %s%n", codes(DYN_EXIT_NAMES));
            out.printf("# pow_method: %s%n", codes(DYN_POW_NAMES));
            out.println("s,a,z,ulp_error,exit,k,pows,em_terms,wasted,switch_k,pole,pow_method,tail_share,amp,prod");
            while (in.next()) {
                final double s = in.getDouble(0);
                final double a = in.getDouble(1);
                if (!(a > 0 && s > 1)) {
                    continue;
                }
                final BigDecimal expected = in.getBigDecimal(2);
                final double z = zetaDynamic(s, a, dc);
                // Read the diagnostics before any other evaluation
                final int exit = dynamicExit;
                final int k = exit == DYN_EXIT_REMAINDER || exit == DYN_EXIT_EM || exit == DYN_EXIT_FORCED ?
                    dynamicExitK : 0;
                final int pows = forwardPowCount;
                final int emTerms = dynamicEmTerms;
                final int wasted = dynamicWastedTerms;
                final int switchK = dynamicSwitchK;
                final boolean pole = dynamicPole;
                final int method = dynamicPowMethod;
                final double share = dynamicTailShare;
                final double amp = dynamicAmp;
                final double e = TestUtils.assertEquals(expected, z, -Double.MAX_VALUE, null, () -> "");
                final boolean same = Double.compare(z, HurwitzZeta.zetaImp(s, a)) == 0;
                n++;
                if (same) {
                    prod++;
                }
                all.add(e);
                exitStats[exit].add(e);
                exitPows[exit] += pows;
                if (method >= 0) {
                    powMethods[method]++;
                }
                out.printf("%s,%s,%s,%s,%d,%d,%d,%d,%d,%d,%d,%d,%s,%s,%d%n",
                    s, a, z, e, exit, k, pows, emTerms, wasted, switchK, pole ? 1 : 0, method,
                    share, amp, same ? 1 : 0);
            }
        }
        report("%s %s: n=%d max %.3f rms %.4f; production match %d%n",
            filename, dc, n, all.getMaxAbs(), all.getRMS(), prod);
        for (int i = 0; i < nExit; i++) {
            if (exitStats[i].size() != 0) {
                report("  %-15s n=%6d (%5.1f%%) pow %5.2f max %.3f rms %.4f%n", DYN_EXIT_NAMES[i],
                    exitStats[i].size(), 100.0 * exitStats[i].size() / n,
                    (double) exitPows[i] / exitStats[i].size(), exitStats[i].getMaxAbs(), exitStats[i].getRMS());
            }
        }
        final StringBuilder sb = new StringBuilder("  x^(1-s):");
        for (int i = 0; i < nPow; i++) {
            if (powMethods[i] != 0) {
                sb.append(' ').append(DYN_POW_NAMES[i]).append(' ').append(powMethods[i]);
            }
        }
        report("%s%n", sb);
    }

    /**
     * List the names with their code (index), e.g. "0=a 1=b".
     *
     * @param names Names.
     * @return the list
     */
    private static String codes(String[] names) {
        final StringBuilder sb = new StringBuilder();
        for (int i = 0; i < names.length; i++) {
            if (i != 0) {
                sb.append(' ');
            }
            sb.append(i).append('=').append(names[i]);
        }
        return sb.toString();
    }

    /**
     * Compare the dynamic zeta implementation with the forward summation zeta
     * implementation (default context) on reference data with {@code a > 0}.
     *
     * <p>Reports for each option: the mean number of power function evaluations, the
     * fraction of each exit type, the mean number of wasted correction terms, and the error
     * statistics. For the default options also reports a histogram of the exit N, and a
     * table of the mean power function evaluations (dynamic/forward) by exponent(a) and
     * s band.
     *
     * @param filename Reference data file
     */
    @ParameterizedTest
    @ValueSource(strings = {
        "hzeta_2p-1020.csv", "hzeta_2p-1021.csv", "hzeta_2p-1022.csv", "hzeta_2p-1023.csv",
        "hzeta_2p-1049.csv", "hzeta_2p-1065.csv", "hzeta_2p-1075.csv",
        "hzeta_domain_2p-1022.csv", "hzeta_domain_2p-1075.csv", "hzeta_rs_domain_a0_1m2p-53_2p108_2p-1075.csv",
        "hzeta_is_2p-1075.csv", "hzeta_is2_11_a1_1.csv", "hzeta_is2_11_a40_41.csv",
        "hzeta_s1_4_a0_1.csv", "hzeta_s1_4_a1_8.csv", "hzeta_s1_4_a1e-16_1e-14.csv",
        "hzeta_s1_4_a8_32.csv", "hzeta_s1_4_a32_2147483648.csv",
        "hzeta_s1_19_a2147483648_10000000000000000.csv", "hzeta_s4_32_a1_8.csv",
        "hzeta_s9_1075_tail.csv", "hzeta_s9_1837_tail.csv", "hzeta_s15_1128_tail.csv",
        "hzeta_s20_1024_ap0.1_subnormal1073.csv", "hzeta_s20_1024_ap1_subnormal1040.csv",
        "hzeta_s20_1024_ap1_subnormal1053.csv", "hzeta_s20_1024_ap9_subnormal1023.csv",
        "hzeta_s32_1024_ap0.1_subnormal1073.csv", "hzeta_s32_1024_ap1_subnormal1040.csv",
        "hzeta_s32_1024_ap1_subnormal1053.csv", "hzeta_s32_1024_ap9_subnormal1023.csv",
    })
    @Disabled("Used to compare the dynamic N zeta implementation")
    void testZetaDynamic(String filename) {
        // Index 0 is the forward summation baseline
        final DynamicContext[] contexts = {
            null,
            DynamicContext.DEFAULT,
            DynamicContext.DEFAULT.withEstimateRatio(Double.POSITIVE_INFINITY),
            DynamicContext.DEFAULT.withEstimateRatio(1),
            DynamicContext.DEFAULT.withEstimateRatio(1.0 / 3),
            DynamicContext.DEFAULT.withCarry(false),
            DynamicContext.DEFAULT.withSplitRule(false),
            DynamicContext.DEFAULT.withCarry(false).withSplitRule(false),
            DynamicContext.DEFAULT.withDirectPow(false),
            DynamicContext.DEFAULT.withSkip(true),
            DynamicContext.DEFAULT.withM(8),
            DynamicContext.DEFAULT.withSchedule(0, 2),
            DynamicContext.DEFAULT.withSchedule(4, 2),
            DynamicContext.DEFAULT.withSchedule(4, 4),
            DynamicContext.DEFAULT.withSchedule(8, 2),
            DynamicContext.DEFAULT.withSchedule(8, 4),
            DynamicContext.DEFAULT.withSchedule(12, 2),
        };
        final int nc = contexts.length;
        final TestUtils.ErrorStatistics[] all = new TestUtils.ErrorStatistics[nc];
        final TestUtils.ErrorStatistics[] sub = new TestUtils.ErrorStatistics[nc];
        final long[] pows = new long[nc];
        final long[][] exits = new long[nc][DYN_EXIT_NAMES.length];
        final long[] wasted = new long[nc];
        final String[] worst = new String[nc];
        final double[] worstE = new double[nc];
        for (int i = 0; i < nc; i++) {
            all[i] = new TestUtils.ErrorStatistics();
            sub[i] = new TestUtils.ErrorStatistics();
        }
        // Default context: histogram of exit N; mean pow by a band and s band
        final int maxN = DynamicContext.DEFAULT.maxN;
        final long[][] histN = new long[DYN_EXIT_NAMES.length][maxN + 2];
        final String[] aBands = {"a<1", "[1,2)", "[2,4)", "[4,8)", "[8,16)", "[16,64)", ">=64"};
        final String[] sBands = {"(1,2]", "(2,4]", "(4,16]", "(16,64]", "(64,350)", ">=350"};
        final long[][] bandN = new long[aBands.length][sBands.length];
        final long[][] bandPow = new long[aBands.length][sBands.length];
        final long[][] bandPow0 = new long[aBands.length][sBands.length];
        // Default context: error by exit relative to the switch to scaling.
        // 0 = not scaled; 1 = scaled from t0; 2 = exit at the switch term; 3 = exit after it
        final int iDefault = 1;
        final String[] switchNames = {"not scaled", "scaled at t0", "exit at switch k", "exit after switch k"};
        final TestUtils.ErrorStatistics[] switchStats = new TestUtils.ErrorStatistics[4];
        final TestUtils.ErrorStatistics[] switchSub = new TestUtils.ErrorStatistics[4];
        for (int i = 0; i < 4; i++) {
            switchStats[i] = new TestUtils.ErrorStatistics();
            switchSub[i] = new TestUtils.ErrorStatistics();
        }
        // Default context: error at bracket exits by the number of correction terms used
        // (k=0 and k>0), the tail share of the result, and the amplification of the
        // x^(1-s) ulp error (tail share * m(result) / m(x^(1-s)))
        final String[] termBins = {"0", "1", "2", "3-4", "5-8", "9-12", "13-16"};
        final double[] shareLimits = {0.25, 0.5, 0.9, 0.99, Double.POSITIVE_INFINITY};
        final double[] ampLimits = {0.75, 1, 1.25, 1.5, 1.75, Double.POSITIVE_INFINITY};
        final TestUtils.ErrorStatistics[][] termStats = new TestUtils.ErrorStatistics[2][termBins.length];
        final TestUtils.ErrorStatistics[] shareStats = new TestUtils.ErrorStatistics[shareLimits.length];
        final TestUtils.ErrorStatistics[] ampStats = new TestUtils.ErrorStatistics[ampLimits.length];
        for (int i = 0; i < termBins.length; i++) {
            termStats[0][i] = new TestUtils.ErrorStatistics();
            termStats[1][i] = new TestUtils.ErrorStatistics();
        }
        for (int i = 0; i < shareLimits.length; i++) {
            shareStats[i] = new TestUtils.ErrorStatistics();
        }
        for (int i = 0; i < ampLimits.length; i++) {
            ampStats[i] = new TestUtils.ErrorStatistics();
        }
        int n = 0;
        try (DataReader in = new DataReader(filename)) {
            while (in.next()) {
                final double s = in.getDouble(0);
                final double a = in.getDouble(1);
                final BigDecimal expected = in.getBigDecimal(2);
                if (!(a > 0 && s > 1)) {
                    continue;
                }
                n++;
                final boolean isSub = expected.doubleValue() < Double.MIN_NORMAL;
                final int ab = a < 1 ? 0 : Math.min(aBands.length - 1,
                    a < 16 ? 1 + Math.getExponent(a) : a < 64 ? 5 : 6);
                final int sb = s <= 2 ? 0 : s <= 4 ? 1 : s <= 16 ? 2 : s <= 64 ? 3 : s < SINGLE_TERM_S ? 4 : 5;
                for (int i = 0; i < nc; i++) {
                    final double z = i == 0 ? zetaForward(s, a) : zetaDynamic(s, a, contexts[i]);
                    final double e = TestUtils.assertEquals(expected, z, -Double.MAX_VALUE, null, () -> "");
                    all[i].add(e);
                    if (isSub) {
                        sub[i].add(e);
                    }
                    if (Math.abs(e) > worstE[i]) {
                        worstE[i] = Math.abs(e);
                        worst[i] = String.format("s=%s, a=%s", s, a);
                    }
                    pows[i] += forwardPowCount;
                    if (i == 0) {
                        bandPow0[ab][sb] += forwardPowCount;
                        continue;
                    }
                    exits[i][dynamicExit]++;
                    wasted[i] += dynamicWastedTerms;
                    if (i == iDefault && (dynamicExit == DYN_EXIT_EM || dynamicExit == DYN_EXIT_REMAINDER ||
                        dynamicExit == DYN_EXIT_FORCED)) {
                        // Last term used: EM exit at k uses t_k; remainder exit (k+1) added t_k
                        final int last = dynamicExit == DYN_EXIT_REMAINDER ? dynamicExitK - 1 : dynamicExitK;
                        final int c = dynamicSwitchK < 0 ? 0 : dynamicSwitchK == 0 ? 1 :
                            last == dynamicSwitchK ? 2 : 3;
                        switchStats[c].add(e);
                        if (isSub) {
                            switchSub[c].add(e);
                        }
                    }
                    if (i == iDefault && dynamicEmTerms >= 0) {
                        final int tm = dynamicEmTerms;
                        final int tb = tm <= 2 ? tm : tm <= 4 ? 3 : tm <= 8 ? 4 : tm <= 12 ? 5 : 6;
                        termStats[dynamicExit == DYN_EXIT_EM0 || dynamicExit == DYN_EXIT_EM0_ASYMPTOTIC ? 0 : 1][tb].add(e);
                        int b = 0;
                        while (dynamicTailShare >= shareLimits[b]) {
                            b++;
                        }
                        shareStats[b].add(e);
                        if (!Double.isNaN(dynamicAmp)) {
                            b = 0;
                            while (dynamicAmp >= ampLimits[b]) {
                                b++;
                            }
                            ampStats[b].add(e);
                        }
                    }
                    if (i == 1) {
                        histN[dynamicExit][Math.min(dynamicExitK, maxN + 1)]++;
                        bandN[ab][sb]++;
                        bandPow[ab][sb] += forwardPowCount;
                    }
                }
            }
        } catch (final IOException ex) {
            Assertions.fail("Failed to load data: " + filename, ex);
        }
        report("%s: n=%d%n", filename, n);
        for (int i = 0; i < nc; i++) {
            final String name = i == 0 ? "forward (M=16, N=" + FORWARD_N + ")" : contexts[i].toString();
            report("  %-26s pow %5.2f", name, (double) pows[i] / n);
            if (i == 0) {
                report("%59s", "");
            } else {
                report(" | trap %5.1f%% em0 %5.1f%% rem %5.1f%% em %5.1f%% forced %5.1f%% | wasted %5.2f",
                    100.0 * (exits[i][DYN_EXIT_SINGLE_TERM] + exits[i][DYN_EXIT_ZERO]) / n,
                    100.0 * (exits[i][DYN_EXIT_EM0_ASYMPTOTIC] + exits[i][DYN_EXIT_EM0]) / n,
                    100.0 * exits[i][DYN_EXIT_REMAINDER] / n, 100.0 * exits[i][DYN_EXIT_EM] / n,
                    100.0 * exits[i][DYN_EXIT_FORCED] / n, (double) wasted[i] / n);
            }
            report(" | max %.3f rms %.4f | sub-normal max %.3f | worst %s%n",
                all[i].getMaxAbs(), all[i].getRMS(), sub[i].getMaxAbs(), worst[i]);
        }
        report("  %s exit N: rem %s; em %s; forced %s%n", contexts[1],
            Arrays.toString(histN[DYN_EXIT_REMAINDER]), Arrays.toString(histN[DYN_EXIT_EM]),
            Arrays.toString(histN[DYN_EXIT_FORCED]));
        for (int i = 0; i < 4; i++) {
            if (switchStats[i].size() != 0) {
                report("  %s %-20s n=%6d max %.3f rms %.4f | sub-normal n=%6d max %.3f rms %.4f%n",
                    contexts[iDefault], switchNames[i], switchStats[i].size(), switchStats[i].getMaxAbs(),
                    switchStats[i].getRMS(), switchSub[i].size(), switchSub[i].getMaxAbs(), switchSub[i].getRMS());
            }
        }
        // Machine readable diagnostic lines: DIAG,file,table,bin,n,max,rms
        for (int k = 0; k < 2; k++) {
            for (int i = 0; i < termBins.length; i++) {
                diag(filename, k == 0 ? "terms k=0" : "terms k>0", termBins[i], termStats[k][i]);
            }
        }
        for (int i = 0; i < shareLimits.length; i++) {
            diag(filename, "share", "<" + shareLimits[i], shareStats[i]);
        }
        for (int i = 0; i < ampLimits.length; i++) {
            diag(filename, "amp", "<" + ampLimits[i], ampStats[i]);
        }
        final StringBuilder sb = new StringBuilder(256);
        sb.append(String.format("  mean pow dynamic/forward (rows)%n  %-8s", ""));
        for (final String b : sBands) {
            sb.append(String.format(" %-20s", "s " + b));
        }
        for (int i = 0; i < aBands.length; i++) {
            sb.append(String.format("%n  %-8s", aBands[i]));
            for (int j = 0; j < sBands.length; j++) {
                final long c = bandN[i][j];
                sb.append(c == 0 ? String.format(" %-20s", "-") :
                    String.format(" %-20s", String.format("%.2f/%.2f (%d)",
                        (double) bandPow[i][j] / c, (double) bandPow0[i][j] / c, c)));
            }
        }
        report("%s%n", sb);
    }

    /**
     * Report a diagnostic line of error statistics: {@code DIAG,file,table,bin,n,max,rms}.
     *
     * @param filename File name
     * @param table Table name
     * @param bin Bin name
     * @param stats Error statistics
     */
    private static void diag(String filename, String table, String bin, TestUtils.ErrorStatistics stats) {
        if (stats.size() != 0) {
            report("DIAG,%s,%s,%s,%d,%.4f,%.5f%n", filename, table, bin, stats.size(),
                stats.getMaxAbs(), stats.getRMS());
        }
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)}
     * when {@code a} is negative. Uses {@link BigDecimal} arithmetic.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     * The domain of {@code a} is expected to be negative.
     *
     * <p>Uses the contexts of the root finder ({@link #zetaNegativeRoot(int, double)}).
     *
     * @param s Argument {@code s > 1} and integer
     * @param a Argument {@code a < 0}
     * @return zeta(s, a)
     */
    private static double zetaNegativeBD(int s, double a) {
        return zetaNegativeRoot(s, a);
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)}
     * when {@code a} is negative. Uses {@link BigDecimal} arithmetic.
     *
     * <p>This is the function used to locate the roots of zeta(s, a) for {@code a < 0}
     * (testDataZetaRoots, testDataNegativeCancellation). The root finder requires the
     * result to be correctly rounded near a root; this is tested on the root resources
     * and the odd s cancellation resources.
     *
     * <p>When there is no cancellation (even {@code s}; odd {@code s} at a half-integer,
     * where the result is {@code zeta(s, 1 - a)}) this function uses a lower precision
     * context for performance. The result may not be correctly rounded: near a rounding
     * tie the context precision is insufficient for the terms closest to the pole and
     * their sum. This does not affect the root finders (even {@code s} has no roots; at a
     * half-integer only the sign of the positive result is used).
     *
     * @param s Argument {@code s > 1} and integer
     * @param a Argument {@code a < 0}
     * @return zeta(s, a)
     * @see Context#ROOT
     * @see Context#ROOT_NO_CANCELLATION
     */
    private static double zetaNegativeRoot(int s, double a) {
        return zetaNegativeBD(s, a, Context.ROOT, Context.ROOT_NO_CANCELLATION);
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)}
     * when {@code a} is negative. Uses {@link BigDecimal} arithmetic.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     * The domain of {@code a} is expected to be negative.
     *
     * @param s Argument {@code s > 1} and integer
     * @param a Argument {@code a < 0}
     * @param context Context for a result with cancellation (odd s).
     * @param contextNoCancellation Context for a result without cancellation (even s; odd s
     * at a half-integer).
     * @return zeta(s, a)
     */
    private static double zetaNegativeBD(int s, double a, Context context,
            Context contextNoCancellation) {
        // a < 0 (non-integer) and s is a positive integer.
        // If s is odd then the negative series sum will be negative
        // and the addition of zeta(s, x > 0) has cancellation.
        // This is largest when a is close to half-integer.

        // Check case of total cancellation.
        final boolean odd = (s & 1) == 1;
        final double ca = Math.ceil(a);
        if (ca == a) {
            // The term 0^-s is infinity
            return Double.POSITIVE_INFINITY;
        }
        final double x = a - ca;
        // Intentional float comparison
        if (odd && x == -0.5) {
            // Use extended precision but evaluated with precision for a double result
            return zeta(s, BigDecimal.ONE.subtract(new BigDecimal(a)), null,
                contextNoCancellation).doubleValue();
        }

        // Handle cancellation as x -> 0.5
        // Note: 0.5^-1024 overflows.
        // Limit of [nextDown(0.5)^-s - nextUp(0.5)^-s] may have terms above 2^1024.
        // 0.5 +/- 2^-54 (requires extended precision as ulp(0.5) is 2^-53)
        // The largest odd s where the difference is finite:
        // var mc = MathContext.DECIMAL128
        // var a = new BigDecimal(Math.nextDown(0.5))
        // var b = BigDecimal.ONE.subtract(a)
        // var s = -1025
        // while (Double.isFinite(a.pow(s, mc).subtract(b.pow(s, mc), mc).doubleValue())) { s -= 2; }
        // s = -1067 : diff = 3.75e308
        if (s >= 1067) {
            // Use the dominant term using closest to zero
            return odd && x > -0.5 ? Double.NEGATIVE_INFINITY : Double.POSITIVE_INFINITY;
        }

        // Odd computation requires twice the precision of a double (17 digits).
        // Even requires some extra.
        final Context c = odd ? context : contextNoCancellation;

        // Compute the two terms either side of zero:
        // -1 < xn < 0 < xn + 1 < 1
        // These are the largest terms and contain most of the error of the function.
        final BigDecimal xn = new BigDecimal(x);
        final BigDecimal xp = BigDecimal.ONE.add(xn);
        final MathContext mc = c.getMathContext();
        final BigDecimal pn = xn.pow(-s, mc);
        final BigDecimal pp = xp.pow(-s, mc);

        // Here the remaining series above and below zero are effectively both zeta
        // evaluations with zeta(s >= 2, a > 1). This is always < 2.
        // Exit early if remaining terms cannot be added.
        final double d = pn.add(pp, mc).doubleValue();
        if (Math.abs(d) > 0x1p106) {
            // Adding to either side will not change a double result
            return d;
        }

        // x = a - ceil(a) : x in -(1, 0)
        // zeta(s, x + 1) + (-1)^s * [ zeta(s, -x) - zeta(s, 1 - a) ]
        // z + za + zb

        BigDecimal z = zeta(s, xp, pp, c);
        BigDecimal za;
        BigDecimal zb;
        // A single call to zeta uses many pow operations;
        // use a direct sum when zeta will use more.
        if (x - a > 2 * (c.getN() + 2)) {
            // Note: The difference (za - zb) incurs cancellation.
            // This should not be an issue as x in -(1, 0)
            // and the series is strongly converging, e.g.
            // zeta(2, 1)  = 1.6449
            // zeta(2, 2)  = 0.6449
            // zeta(2, 30) = 0.0339
            // Significant cancellation (leading digits the same) is not possible.
            // Take care to change the sign of a provided result for the zeta method.
            za = zeta(s, xn.negate(), pn.abs(), c);
            zb = zeta(s, BigDecimal.ONE.subtract(new BigDecimal(a)), null, c);
            // Both terms are positive. Correct the sign for final addition.
            if (odd) {
                za = za.negate();
            } else {
                zb = zb.negate();
            }
        } else {
            // Sum terms in ascending order of magnitude.
            // Use a double to track the iterations, and mirror with a BigDecimal.
            za = pn;
            zb = BigDecimal.ZERO;
            BigDecimal ba = new BigDecimal(a);
            for (double aa = a; aa < x; aa += 1.0) {
                zb = zb.add(ba.pow(-s, mc), mc);
                ba = ba.add(BigDecimal.ONE);
            }
        }

        // Sum in magnitude order. Use the scale for a fast comparison of magnitude
        // as all results have the same precision: base 10 exponent = precision - scale - 1
        // Smaller scale is a bigger value.
        if (za.scale() < z.scale()) {
            final BigDecimal tmp = za;
            za = z;
            z = tmp;
        }
        // za < z
        if (zb.scale() < z.scale()) {
            final BigDecimal tmp = zb;
            zb = z;
            z = tmp;
        }
        // za,zb < z
        return za.add(zb, mc).add(z, mc).doubleValue();
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)}.
     *
     * <p>Uses a dynamic number of forward terms N: the terms {@code (a+k)^-s} are computed
     * in ascending k and kept. At each x = a + k the Euler-Maclaurin tail is tested: it
     * converges at the first term that cannot change the result (below
     * {@code eps * estimate}); it fails if a term is not smaller than the previous term
     * (divergence) or after M terms. On failure the term at x is added to the forward sum
     * and the tail is tested at x + 1. The context N is the maximum k: the tail at
     * {@code a + N} is used truncated at its smallest term (forced exit).
     *
     * <p>Before each forward term the remainder exit is tested: the sum of the terms
     * {@code (a+j)^-s} for {@code j >= k} is bounded by {@code (a+k)^-s (1 + (a+k)/(s-1))}.
     * If the bound is below {@code eps * estimate} the result is the sum of the kept terms.
     * The test uses logarithms in double precision (no power and no underflow). At k = 1
     * this is the single term case (large s, or a large first term when a < 1) for any
     * domain; a fixed threshold on s is only valid inside the domain of zeta.
     *
     * <p>On exit the kept terms are summed in ascending order of magnitude at the
     * MathContext precision. The convergence tests use a low precision running estimate
     * of the sum (only the magnitude is required).
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     * The domain of {@code a} is expected to be positive.
     *
     * @param s Argument {@code s > 1}
     * @param a Argument {@code a > 0}
     * @param a0 {@code a^-s} (can be null)
     * @param c Evaluation context.
     * @return zeta(s, a)
     */
    private static BigDecimal zeta(int s, BigDecimal a, BigDecimal a0, Context c) {
        final int maxN = c.getN();
        final int m = c.getM();
        final MathContext mc = c.getMathContext();
        final BigDecimal eps = new BigDecimal(c.getEps());
        final BigDecimal s1 = BigDecimal.valueOf(s - 1);
        final boolean usePow = c.isSet(Context.TAIL_POW);
        // Forward terms (a+k)^-s
        final BigDecimal[] terms = new BigDecimal[maxN + 1];
        // Low precision estimate of the forward sum
        BigDecimal estimate = BigDecimal.ZERO;
        final double logEps = Math.log(c.getEps());
        final double ad = a.doubleValue();
        lastRemainderExit = false;
        for (int k = 0;; k++) {
            if (k != 0) {
                // Remainder exit: sum_{j>=k} (a+j)^-s <= (a+k)^-s (1 + (a+k)/(s-1))
                final double xk = ad + k;
                final double logRem = -s * Math.log(xk) + Math.log1p(xk / (s - 1));
                if (logRem <= logEps + log2(estimate) * LN2) {
                    lastN = k;
                    lastRemainderExit = true;
                    BD_EXIT_COUNT[0]++;
                    // Sum in ascending order of magnitude: terms k-1 .. 0
                    BigDecimal sum = terms[k - 1];
                    for (int i = k - 2; i >= 0; i--) {
                        sum = sum.add(terms[i], mc);
                    }
                    return sum;
                }
            }
            final BigDecimal x = a.add(BigDecimal.valueOf(k));
            // x^-s; the first term may be provided
            final BigDecimal px = k == 0 && a0 != null ? a0 : x.pow(-s, mc);
            terms[k] = px;
            // Integral term I = x^(1-s) / (s-1) and the first tail term x^-s / 2
            final BigDecimal ti = px.multiply(x, mc).divide(s1, mc);
            final BigDecimal th = px.multiply(BD_HALF);
            final BigDecimal stop = estimate.add(ti, MC_ESTIMATE).add(th, MC_ESTIMATE).multiply(eps, MC_ESTIMATE);

            // T: sum_j B_2j / (2j)! (s)_(2j-1) x^-(2j-1+s), alternating in sign
            final boolean force = k >= maxN;
            // Rising factorial term : (s)_{2j-1}
            BigDecimal f = BigDecimal.valueOf(s);
            // (x)^-(2j-1+s), initialised to x^-(1+s)
            BigDecimal p = px.divide(x, mc);
            final BigDecimal x2 = usePow ? null : BigDecimal.ONE.divide(x.multiply(x), mc);
            BigDecimal tsum = BigDecimal.ZERO;
            BigDecimal previous = null;
            boolean converged = false;
            int j;
            for (j = 0; j < m; j++) {
                final BigDecimal t = f.multiply(p, mc).multiply(FBD[j], mc);
                final BigDecimal at = t.abs();
                // Stop before a term that cannot change the result
                if (at.compareTo(stop) <= 0) {
                    converged = true;
                    break;
                }
                // Divergence: the term is not smaller than the previous term
                if (previous != null && at.compareTo(previous) >= 0) {
                    break;
                }
                previous = at;
                tsum = tsum.add(t, mc);
                // p = x^-(2j-1+s)
                p = usePow ? x.pow(-(2 * j + 3 + s), mc) : p.multiply(x2, mc);
                // f = s * (s+1) * (s+2) * ... * (s+2j-2)
                f = f.multiply(BigDecimal.valueOf((s + (2L * j) + 1) * (s + (2L * j) + 2)), mc);
            }
            // Exit with the Euler-Maclaurin tail at x = a + k. Either the tail converged
            // (a term cannot change the result: truncate there), or k reached the maximum
            // N (forced: the tail is truncated at its smallest term, or after M terms).
            // The context N and M are chosen for the worst case of convergence over the
            // supported domain of zeta (testTailConvergenceModel). The other exit, when
            // the forward sum alone is the result (e.g. large s, or a dominant a^-s for
            // a < 1), is the remainder exit at the start of the loop.
            if (converged || force) {
                // Used to histogram convergence when testing
                M[j]++;
                lastN = k;
                BD_EXIT_COUNT[converged ? 1 : 2]++;
                // Sum in ascending order of magnitude: T, x^-s / 2, terms k-1 .. 1
                BigDecimal sum = tsum.add(th, mc);
                for (int i = k - 1; i > 0; i--) {
                    sum = sum.add(terms[i], mc);
                }
                // When a in [0, 1] t0 may be the dominant term. Add I and t0 in magnitude order.
                if (k == 0) {
                    return sum.add(ti, mc);
                }
                final BigDecimal t0 = terms[0];
                if (t0.compareTo(ti) > 0) {
                    return sum.add(ti, mc).add(t0, mc);
                }
                return sum.add(t0, mc).add(ti, mc);
            }
            estimate = estimate.add(px, MC_ESTIMATE);
        }
    }

    /**
     * Calculates the sum of terms of the power series.
     *
     * <pre>
     *      b     1
     *   sum     ---
     *      k=a  k^s
     * </pre>
     *
     * <p>Assumes {@code a} and {@code b} are negative and separated by an integer
     * distance; and {@code exponent >= 2} and integer.
     *
     * <p>Large ranges may be evaluated using a difference of zeta functions.
     *
     * <p>This method is a reproduction of the logic in {@link #zetaNegativeBD(int, double)}
     * so the magnitude of terms that cancel can be computed in the search to find
     * the roots (see {@link #testDataZetaRoots(int, int, int, int)}).
     *
     * @param a First term in the series to calculate (negative non-integer).
     * @param x Last term in the series inclusive (negative non-integer); result provided.
     * @param s Exponent (positive integer).
     * @param c Evaluation context.
     * @return the sum
     */
    private static BigDecimal negativeSeriesSum(double a, double x, int s, Context c) {
        final MathContext mc = c.getMathContext();
        final BigDecimal pn = new BigDecimal(x).pow(-s, mc);
        // A single call to zeta uses many pow operations;
        // use a direct sum when zeta will use more.
        if (x - a > 2 * (c.getN() + 2)) {
            // Note: The difference incurs cancellation.
            // This should not be an issue as x in -(1, 0)
            // and the series is strongly converging, e.g.
            // zeta(2, 1)  = 1.6449
            // zeta(2, 2)  = 0.6449
            // zeta(2, 30) = 0.0339
            // Significant cancellation (leading digits the same) is not possible.
            // Take care to change the sign of a provided result for the zeta method.
            final BigDecimal za = zeta(s, new BigDecimal(-x), pn.abs(), c);
            final BigDecimal zb = zeta(s, BigDecimal.ONE.subtract(new BigDecimal(a)), null, c);
            final BigDecimal r = za.subtract(zb, mc);
            return (s & 1) == 1 ? r.negate() : r;
        }

        // Sum terms in ascending order of magnitude.
        // Use a double to track the iterations, and mirror with a BigDecimal.
        BigDecimal zb = BigDecimal.ZERO;
        BigDecimal ba = new BigDecimal(a);
        for (double aa = a; aa < x; aa += 1.0) {
            zb = zb.add(ba.pow(-s, mc), mc);
            ba = ba.add(BigDecimal.ONE);
        }
        return zb.add(pn, mc);
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)}
     * when {@code a} is negative. Uses double-double ({@link DD}) arithmetic.
     *
     * <p>This method is very similar to the BigDecimal variant
     * {@link #zetaNegativeBD(int, double)}.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     * The domain of {@code a} is expected to be negative.
     *
     * <p>Comparison with production ({@link HurwitzZeta}): production does not use this
     * method. Odd s uses the joint pass; for even s the double precision method
     * ({@link #zetaNegativeDoubleScaled}) always achieves the precision (no measured case
     * requires the double-double fallback), so production has no fallback.
     *
     * @param s Argument {@code s > 1} and integer
     * @param a Argument {@code a < 0}
     * @return zeta(s, a)
     */
    private static double zetaNegativeDD(int s, double a) {
        // a < 0 (non-integer) and s is a positive integer.
        // If s is odd then the negative series sum will be negative
        // and the addition of zeta(s, x > 0) has cancellation.
        // This is largest when a is close to half-integer.

        // Check case of total cancellation.
        final boolean odd = (s & 1) == 1;
        final double ca = Math.ceil(a);
        if (ca == a) {
            // The term 0^-s is infinity
            return Double.POSITIVE_INFINITY;
        }

        // Exponent for fractional representation
        final int[] exp = {0};

        final double x = a - ca;
        // Intentional float comparison
        if (odd && x == -0.5) {
            // Use extended precision but evaluated with precision for a double result.
            final DD r = zeta(s, DD.ofDifference(1, a), null, exp, Context.DD_DOUBLE);
            return Math.scalb(r.hi(), exp[0]);
        }

        // Handle cancellation as x -> 0.5
        // Note: 0.5^-1024 overflows.
        // Limit of [nextDown(0.5)^-s - nextUp(0.5)^-s] may have terms above 2^1024.
        // 0.5 +/- 2^-54 (requires extended precision as ulp(0.5) is 2^-53)
        // The largest odd s where the difference is finite:
        // var mc = MathContext.DECIMAL128
        // var a = new BigDecimal(Math.nextDown(0.5))
        // var b = BigDecimal.ONE.subtract(a)
        // var s = -1025
        // while (Double.isFinite(a.pow(s, mc).subtract(b.pow(s, mc), mc).doubleValue())) { s -= 2; }
        // s = -1067 : diff = 3.75e308
        if (s >= 1067) {
            // Use the dominant term using closest to zero
            return odd && x > -0.5 ? Double.NEGATIVE_INFINITY : Double.POSITIVE_INFINITY;
        }

        // Compute the two terms either side of zero:
        // -1 < x < 0 < x + 1 < 1
        // These are the largest terms and contain most of the error of the function.
        final DD xn = DD.of(x);
        final DD xp = DD.ONE.add(x);
        final long[] expn = {0};
        final long[] expp = {0};
        final DD pn = DDMath.pow(xn, -s, expn);
        final DD pp = DDMath.pow(xp, -s, expp);
        final long diff = expp[0] - expn[0];
        if (Math.abs(diff) > 106) {
            // Cannot add these terms given the largest is [0.5, 1.0) with ulp 2^-106.
            // All other individual terms are smaller so further DD computation is not possible.
            return diff > 0 ?
                Math.scalb(pp.hi(), intExponent(expp[0])) :
                Math.scalb(pn.hi(), intExponent(expn[0]));
        }

        // Here the remaining series above and below zero are effectively both zeta
        // evaluations with zeta(s >= 2, a > 1). This is always < 2; any individual term x^-s < 1.
        // Exit early if remaining terms cannot be added.
        // The result can be finite even if the terms are infinite. However
        // we do not support further computation from infinite terms so check
        // if anything can be added to these terms.
        if (Math.max(expn[0], expp[0]) > 106) {
            // Limit of double-double arithmetic
            // Add a scaled term avoiding overflow by re-scaling after the sum
            return Math.scalb(
                HurwitzZetaTest.accurateAdd(pn, pp.scalb((int) diff)).hi(),
                intExponent(expn[0])
            );
        }

        // x = a - ceil(a) : x in -(1, 0)
        // zeta(s, x + 1) + (-1)^s * [ zeta(s, -x) - zeta(s, 1 - a) ]
        // z + za + zb

        // Worst case single term cancellation:
        // priority = exponent(max(a, b)) - exponent(a - b)
        // Cancellation is worst when s is small as the two terms are closer.
        // pow(0.5 + 2^-54, -3) - pow(0.5 - 2^-54, -3)  // 0.5+2^-54 requires extended precision
        // exponent(8.0) - exponent(5.33E-15) = 3 - -48 = 51 bits

        // We have the two largest power terms for each side.
        // The remaining terms are increasingly smaller. Computing with
        // double-double (DD) precision for the zeta evaluations should handle cancellation.

        // Evaluate zeta with extra precision
        final Context c = odd ? Context.DD_DOUBLE_DOUBLE : Context.DD_DOUBLE;

        // Use scaled terms in the DD implementation.
        // This allows correct convergence of the tail when sub-normal.

        exp[0] = intExponent(expp[0]);
        DD z = zeta(s, xp, pp, exp, c);
        int ez = exp[0];

        DD za;
        DD zb;
        int eza;
        int ezb;
        // A single call to zeta uses many pow operations;
        // use a direct sum when zeta will use more.
        // Prepare the exponent for the term we have.
        exp[0] = intExponent(expn[0]);
        if (x - a > 2 * (c.getN() + 2)) {
            // Note: The difference (za - zb) incurs cancellation.
            // This should not be an issue as x in -(1, 0)
            // and the series is strongly converging, e.g.
            // zeta(2, 1)  = 1.6449
            // zeta(2, 2)  = 0.6449
            // zeta(2, 30) = 0.0339
            // Significant cancellation (leading digits the same) is not possible.
            // Take care to change the sign of a provided result for the zeta method.
            za = zeta(s, xn.negate(), pn.abs(), exp, c);
            eza = exp[0];
            zb = zeta(s, DD.ofDifference(1, a), null, exp, c);
            ezb = exp[0];
            // Both terms are positive. Correct the sign for final addition.
            if (odd) {
                za = za.negate();
            } else {
                zb = zb.negate();
            }
        } else {
            // Sum terms in ascending order of magnitude
            // Using a double to track the iterations is fine as (a+n) is exact until > x.
            za = pn;
            eza = exp[0];
            zb = DD.ZERO;
            ezb = 0;
            // Power function for the series (allows switching to a faster pow)
            final ScaledPowOperator powS = c.isSet(Context.EXT_POW_SERIES) ? DDMath::pow : DD::pow;
            final BiFunction<DD, DD, DD> addS = c.isSet(Context.AA_SERIES) ? HurwitzZetaTest::accurateAdd : DD::add;
            final long[] e = {0};
            for (double aa = a; aa < x; aa += 1.0) {
                final DD r = powS.apply(DD.of(aa), -s, e);
                zb = add(zb, ezb, r, intExponent(e[0]), exp, addS);
                ezb = exp[0];
            }
            // s >= 2. For any -1 < x < 0 : |x|^-s > zeta(s, |x|+1)
            // No sort required for the summation by magnitude
        }

        // Sum in magnitude order
        final BiFunction<DD, DD, DD> add = c.isSet(Context.AA_TERMS) ? HurwitzZetaTest::accurateAdd : DD::add;
        // zb < za : check z against za
        if (ez > eza) {
            // za,zb < z
            za = add(za, eza, zb, ezb, exp, add);
            eza = exp[0];
        } else {
            // z,zb < za
            z = add(z, ez, zb, ezb, exp, add);
            ez = exp[0];
        }
        // Note: DD result could be used in evaluating the polygamma function.
        // The support domain would have to be expanded as a sub-normal zeta can
        // be multiplied by a large factorial term:
        // psi(n, z) = (-1)^(n+1) n! zeta(n+1, z)
        z = add(za, eza, z, ez, exp, add);
        return Math.scalb(z.hi(), exp[0]);
    }

    /**
     * Helper function to add the fractional representation of two DD numbers.
     *
     * <p>Note a DD has a floating mantissa of 106+ bits. This method adds terms
     * whose exponents differ by up to 109 bits; a smaller term is ignored. This
     * matches the 2^-109 tolerance of the double-double context. The first ignored
     * difference (110 bits) would change the result with probability ~0.125.
     * See {@link #testFractionalAddAssumptions()}.
     *
     * @param a Addend a.
     * @param ae Exponent of a.
     * @param b Addend b.
     * @param be Exponent of b.
     * @param e Exponent of the result.
     * @param add Addition operator.
     * @return the fraction part of the result
     */
    private static DD add(DD a, int ae, DD b, int be, int[] e, BiFunction<DD, DD, DD> add) {
        // Add if the overlap is within 109-bits.
        final long diff = (long) ae - be;
        if (Math.abs(diff) > 109) {
            // Special case where the exponent of zero is 0.
            // This may be larger than the exponent of the other term.
            if (ae > be) {
                if (a.isZero()) {
                    e[0] = be;
                    return b;
                }
                e[0] = ae;
                return a;
            } else {
                if (b.isZero()) {
                    e[0] = ae;
                    return a;
                }
                e[0] = be;
                return b;
            }
        }
        final DD r = add.apply(b, a.scalb((int) diff)).frexp(e);
        e[0] = addExponent(e[0], be);
        return r;
    }

    /**
     * Helper function to add the two exponents and maintain the [min, max]
     * range of an integer.
     *
     * @param a Exponent.
     * @param b Exponent.
     * @return (a + b) within the range of an integer
     * @see Integer#MIN_VALUE
     * @see Integer#MAX_VALUE
     */
    private static int addExponent(int a, int b) {
        // Use the tested version
        return SpecialMath.addAsInt(a, b);
    }

    /**
     * Clip the long exponent to an integer range.
     *
     * <p>Note that use of a direct cast to {@code int} is a 32-bit truncation. If all
     * lower bits are zero but the high 32-bits contain non-zero bits then a cast is
     * incorrect. This method ensures {@code long} exponents generated from large
     * power computations are clipped to the range {@code [-(2^31), 2^31)}. This is
     * sufficient to detect infinite or zero values, and correctly scale results
     * using {@link Math#scalb(double, int)} or {@link DD#scalb(int)}.
     *
     * @param e Exponent.
     * @return the exponent as the closest integer
     */
    private static int intExponent(long e) {
        // Use the tested version
        return SpecialMath.toInt(e);
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)}.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     * The domain of {@code a} is expected to be positive.
     *
     * <p>Support for sub-normal double values is provided by returning the
     * result using a fractional representation in {@code [0.5, 1)} with
     * a base-2 exponent.
     *
     * <p>The first term can be provided. This must be the fractional representation
     * with the exponent in {@code exp}.
     *
     * <p>Comparison with production ({@code HurwitzZeta.zetaDD}): production uses a single
     * configuration, the context {@link Context#DD_DOUBLE_DOUBLE}, as constants. It is only
     * called with {@code a >= 1} and no precomputed {@code a0}, so it has no single term exit.
     * It has no remainder exit (the forward sum alone): when the remainder is negligible the
     * Euler-Maclaurin tail is also negligible and the tail exit is equally accurate (not
     * bitwise identical). The remainder bound is computed only for the power switch. The
     * remainder exit is not used by the production calls (argument {@code 1-a} or
     * {@code u+m} for odd {@code s <= 31}).
     *
     * @param s Argument {@code s > 1}, expected {@code s < 1024}
     * @param a Argument {@code a > 0}
     * @param a0 {@code a^-s} (can be null; if non-null it is assumed to be finite)
     * @param exp base-2 exponent of the result.
     * @param c Evaluation context.
     * @return zeta(s, a) fractional part in [0.5, 1)
     * @see DD#frexp(int[])
     */
    private static DD zeta(int s, DD a, DD a0, int[] exp, Context c) {
        // Note:
        // The power function uses a long exponent to support the full range
        // of a double to an integer power: (2^1024)^(2^31) = 2^(2^10 * 2^31) = 2^(2^41)
        // Here we can clip the long to an integer. The final result is either
        // infinite or zero if the exponent is outside [-1075, 1024) so special
        // routines are used to clip the long exponents to integer and add them
        // without exceeding the range of an integer.
        // Only the first term is above 1; all other terms are < 1 and can be added
        // exactly even if sub-normal.
        // Since scaling of the power result would be required to add in standard representation
        // the cost of this is an additional re-scaling (scalb) after each addition. This
        // is negligible compared to the cost of a power function evaluation.

        final long[] e = {0};

        // Power function and add function (allows switching to a faster method for the series)
        final ScaledPowOperator pow = c.isSet(Context.EXT_POW_TERMS) ? DDMath::pow : DD::pow;
        ScaledPowOperator powS = c.isSet(Context.EXT_POW_SERIES) ? DDMath::pow : DD::pow;
        final BiFunction<DD, DD, DD> add = c.isSet(Context.AA_TERMS) ? HurwitzZetaTest::accurateAdd : DD::add;
        final BiFunction<DD, DD, DD> addS = c.isSet(Context.AA_SERIES) ? HurwitzZetaTest::accurateAdd : DD::add;
        // Switch the series power to DD.pow when its error cannot change the result.
        // DD.pow(x, n) relative error is ~2|n| eps (eps = 2^-106; measured max < 2|n|
        // for |n| > 3, 3.5 (|n| - 1) for |n| = 2, 3). All remaining terms sum to R_k, so the
        // added error is < 2s eps R_k. Require this below the context epsilon relative to
        // the kept sum S_k, with a factor 2 margin: R_k <= S_k * epsilon / (4 s eps).
        boolean powSwitch = c.isSet(Context.POW_SWITCH) && c.isSet(Context.EXT_POW_SERIES);
        final double logSwitch = Math.log(c.getEps() * 0x1.0p106 / (4.0 * s));
        lastSwitchedTerms = 0;
        boolean switched = false;

        // First term may be provided
        final DD t0;
        final int et0;
        if (a0 == null) {
            t0 = pow.apply(a, -s, e);
            et0 = intExponent(e[0]);
        } else {
            t0 = a0;
            et0 = exp[0];
        }

        // Large a: no asymptotic trap is required. At k=0 the Euler-Maclaurin tail at x = a
        // converges at its first term when s(s-1)/(12 a^2) is below epsilon (a > ~s 2^53
        // for epsilon 2^-109); the result is then I + t0/2 (DLMF 25.11.43) with no forward
        // terms. Below this the required correction terms are added at k=0.

        // Single term exit (t0 can be large if 0 < a < 1).
        // t0 >= 2^(et0-1) and the remaining terms sum to zeta(s, a+1) <= zeta(2, 1) < 2.
        // The relative remainder is < 2^(2-et0): negligible if 2^(2-et0) <= eps.
        // (The remainder exit at k=1 also tests this with a tighter bound.)
        if (et0 >= 2 - Math.getExponent(c.getEps())) {
            DD_EXIT_COUNT[0]++;
            exp[0] = et0;
            return t0;
        }
        // Now any (a+n)^-s cannot overflow and the sum cannot overflow.
        // However the terms may be sub-normal and we can add them using a fractional
        // representation with a separate base 2 exponent.

        // Dynamic N (as the BigDecimal implementation): the terms (a+k)^-s are computed in
        // ascending k and kept. At each x = a + k: a remainder exit (before the power);
        // then the Euler-Maclaurin tail at x is tested (converged, diverged or M terms).
        // On exit the kept terms are summed in ascending order of magnitude: a
        // double-double sum is only accurate to ~106 bits when the terms ascend.
        // The convergence tests use a natural log estimate of the forward sum.
        final int maxN = c.getN();
        final int m = c.getM();
        final boolean usePow = c.isSet(Context.TAIL_POW);
        final double logEps = Math.log(c.getEps());
        final DD[] terms = new DD[maxN + 1];
        final int[] eterms = new int[maxN + 1];
        terms[0] = t0;
        eterms[0] = et0;
        double logEst = Double.NEGATIVE_INFINITY;
        lastRemainderExit = false;
        for (int k = 0;; k++) {
            if (k != 0) {
                // Remainder exit: sum_{j>=k} (a+j)^-s <= (a+k)^-s (1 + (a+k)/(s-1))
                final double xk = a.hi() + k;
                final double logRem = -s * Math.log(xk) + Math.log1p(xk / (s - 1));
                if (ddRemainderExit && logRem <= logEps + logEst) {
                    lastN = k;
                    lastRemainderExit = true;
                    DD_EXIT_COUNT[1]++;
                    DD_EXIT_K[0][k]++;
                    // Sum in ascending order of magnitude: terms k-1 .. 0
                    DD sum = terms[k - 1];
                    int es = eterms[k - 1];
                    for (int i = k - 2; i >= 0; i--) {
                        sum = add(sum, es, terms[i], eterms[i], exp, add);
                        es = exp[0];
                    }
                    exp[0] = es;
                    return sum;
                }
                if (powSwitch && logRem <= logSwitch + logEst) {
                    powS = DD::pow;
                    powSwitch = false;
                    switched = true;
                }
                if (switched) {
                    lastSwitchedTerms++;
                }
            }
            final DD x = a.add(k);
            // x^-s
            if (k != 0) {
                terms[k] = powS.apply(x, -s, e);
                eterms[k] = intExponent(e[0]);
            }
            final DD px = terms[k];
            final int epx = eterms[k];
            // Estimate of the integral term I = x^(1-s) / (s-1) = x^-s * x / (s-1)
            // Natural log of x^-s (the fraction log is shared by the estimates below)
            final double logPxf = Math.log(Math.abs(px.hi()));
            final double logPx = logPxf + epx * LN2;
            final double logI = logPx + Math.log(x.hi() / (s - 1));
            // First tail term x^-s / 2
            final int eth = addExponent(epx, -1);
            final double logStop = logEps + TailModel.logAddExp(logEst,
                TailModel.logAddExp(logI, logPxf + eth * LN2));
            // Stop threshold as a fraction and power of 2: exp(logStop) = mStop * 2^cStop,
            // mStop in [0.5, 1]. The tail terms are compared using their exponent
            // (no log in the loop).
            final long cStop = (long) Math.ceil(logStop / LN2);
            final double mStop = Math.exp(logStop - cStop * LN2);

            // T: sum_j B_2j / (2j)! (s)_(2j-1) x^-(2j-1+s), alternating in sign.
            // Terms use a fractional representation (no overflow or underflow).
            final boolean force = k >= maxN;
            // Rising factorial term : (s)_{2j-1}
            DD f = DD.of(s).frexp(exp);
            long ef = exp[0];
            // x^-(2j-1+s), initialised to x^-(1+s) = x^-s / x
            // Divide by the fraction of x: the DD split overflows for |x| > 2^996.
            final DD xf = x.frexp(exp);
            final int ex = exp[0];
            DD p = px.divide(xf).frexp(exp);
            long ep = (long) epx + exp[0] - ex;
            // x^-2 for the multiplication; computed on first use
            DD x2 = null;
            long ex2 = 0;
            // The tail sum is null until the first term is added.
            // Avoids addition of fractional representation to zero (which has a zero exponent).
            DD tsum = null;
            int etsum = 0;
            // Previous term |t| = mPrev * 2^ePrev
            long ePrev = Long.MAX_VALUE;
            double mPrev = 0;
            boolean converged = false;
            int j;
            for (j = 0; j < m; j++) {
                if (j != 0) {
                    // p = x^-(2j-1+s)
                    if (usePow) {
                        p = powS.apply(x, -(2 * j + 1 + s), e);
                        ep = e[0];
                    } else {
                        if (x2 == null) {
                            // Divide by x^2 using multiplication
                            x2 = pow.apply(x, -2, e);
                            ex2 = e[0];
                        }
                        p = p.multiply(x2).frexp(exp);
                        ep += exp[0] + ex2;
                    }
                    // f = s * (s+1) * (s+2) * ... * (s+2j-2)
                    // compute the multiplicand as a long as it cannot overflow when M is small
                    f = f.multiply((s + (2L * j) - 1) * (s + (2L * j))).frexp(exp);
                    ef += exp[0];
                }
                // FDD is finite. f*p in [0.25, 2).
                final DD t = f.multiply(p).multiply(FDD[j]).frexp(exp);
                final long et = ef + ep + exp[0];
                final double mt = Math.abs(t.hi());
                // Stop before a term that cannot change the result.
                // |t| < 2^et as mt in [0.5, 1]; if et == cStop compare the fractions.
                if (et < cStop || et == cStop && mt <= mStop) {
                    converged = true;
                    break;
                }
                // Divergence: the term is not smaller than the previous term
                if (et > ePrev || et == ePrev && mt >= mPrev) {
                    break;
                }
                ePrev = et;
                mPrev = mt;
                if (tsum == null) {
                    tsum = t;
                    etsum = intExponent(et);
                } else {
                    tsum = add(tsum, etsum, t, intExponent(et), exp, addS);
                    etsum = exp[0];
                }
            }
            // Exit with the Euler-Maclaurin tail at x = a + k (see the BigDecimal
            // implementation). The forward sum alone is the remainder exit above.
            if (converged || force) {
                // Used to histogram convergence when testing
                M[j]++;
                lastN = k;
                DD_EXIT_COUNT[converged ? 2 : 3]++;
                DD_EXIT_K[1][k]++;
                // I may dominate the result: compute x^(1-s) with the power function for
                // the important terms (the estimate above uses the series power).
                DD ti = pow.apply(x, 1 - s, e);
                final long el = e[0];
                ti = ti.divide(s - 1).frexp(exp);
                final int eti = intExponent(el + exp[0]);
                // Sum in ascending order of magnitude: T, x^-s / 2, terms k-1 .. 1
                DD sum = px;
                int es = eth;
                if (tsum != null) {
                    sum = add(tsum, etsum, px, eth, exp, addS);
                    es = exp[0];
                }
                for (int i = k - 1; i > 0; i--) {
                    sum = add(sum, es, terms[i], eterms[i], exp, addS);
                    es = exp[0];
                }
                if (k == 0) {
                    return add(sum, es, ti, eti, exp, add);
                }
                // When a in [0, 1] t0 may be the dominant term. Add I and t0 in magnitude order.
                if (et0 > eti) {
                    sum = add(sum, es, ti, eti, exp, add);
                    return add(sum, exp[0], t0, et0, exp, add);
                }
                sum = add(sum, es, t0, et0, exp, add);
                return add(sum, exp[0], ti, eti, exp, add);
            }
            logEst = TailModel.logAddExp(logEst, logPx);
        }
    }

    /**
     * Helper function to compute a BigDecimal result using the DD zeta implementation.
     *
     * @param s Argument {@code s > 1}, expected {@code s < 1024}
     * @param a Argument {@code a > 0}
     * @param c Evaluation context.
     */
    private static BigDecimal zeta(int s, DD a, Context c) {
        final int[] exp = {0};
        final DD r = HurwitzZetaTest.zeta(s, a, null, exp, c);
        return toBigDecimal(r, exp[0]);
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)}
     * when {@code a} is negative. Uses double arithmetic.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     * The domain of {@code a} is expected to be negative.
     *
     * @param s Argument {@code s > 1} and integer
     * @param a Argument {@code a < 0}
     * @param firstTerm if true use double-double for the first terms
     * @return zeta(s, a)
     */
    private static double zetaNegative(int s, double a, boolean firstTerm) {
        // a < 0 (non-integer) and s is a positive integer.
        // If s is odd then the negative series sum will be negative
        // and the addition of zeta(s, x > 0) has cancellation.
        // This is largest when a is close to half-integer.

        // Check case of total cancellation.
        final boolean odd = (s & 1) == 1;
        final double ca = Math.ceil(a);
        if (ca == a) {
            // The term 0^-s is infinity
            return Double.POSITIVE_INFINITY;
        }

        // Evaluation context for zeta. Use the default optimised for double precision.
        final Context c = Context.DOUBLE;
        final PowOperator pow = Context::extPow;

        final double x = a - ca;
        // Intentional float comparison
        if (odd && x == -0.5) {
            return zeta(s, 1 - a, pow.apply(-a, 1, -s), c);
        }

        // Compute the dominant term using closest to zero: x or 1+x.
        // This optionally is performed using double-double precision.
        if (firstTerm) {
            // Copy from DD implementation
            if (s >= 1067) {
                // Use the dominant term using closest to zero
                return odd && x > -0.5 ? Double.NEGATIVE_INFINITY : Double.POSITIVE_INFINITY;
            }
            // Compute the two terms either side of zero:
            // -1 < xn < 0 < xn + 1 < 1
            // These are the largest terms and contain most of the error of the function.
            final DD xn = DD.of(x);
            final DD xp = DD.ONE.add(x);
            final long[] expn = {0};
            final long[] expp = {0};
            DD pn = DDMath.pow(xn, -s, expn);
            DD pp = DDMath.pow(xp, -s, expp);
            final long diff = expp[0] - expn[0];
            if (Math.abs(diff) > 106) {
                // Cannot add these terms given the largest is [0.5, 1.0) with ulp 2^-106.
                // All other individual terms are smaller so further DD computation is not possible.
                return diff > 0 ?
                    pp.scalb(intExponent(expp[0])).hi() :
                    pn.scalb(intExponent(expn[0])).hi();
            }
            // Add the smallest to the largest avoiding overflow by re-scaling after the sum
            final DD sum = pn.add(pp.scalb((int) diff)).scalb(intExponent(expn[0]));

            // Rescale terms
            pp = pp.scalb(intExponent(expp[0]));
            pn = pn.scalb(intExponent(expn[0]));

            // Here the remaining series above and below zero are effectively both zeta
            // evaluations with zeta(s >= 2, a > 1). This is always < 2; any individual term x^-s < 1.
            // Exit early if remaining terms cannot be added.
            if (Math.abs(sum.hi()) > 0x1p53) {
                // Limit of double arithmetic
                return sum.hi();
            }

            // The following is an adaption of the pure double implementation
            // to compute the zeta terms without the already known first terms in DD precision.

            // x = a - ceil(a) : x in -(1, 0)
            // (x+1)^-s + zeta(s, x + 2) + (-1)^s * [ -x^-s + zeta(s, 1-x) - zeta(s, 1 - a) ]
            // z + za + zb

            // We have the two largest power terms for each side.
            // The remaining terms are increasing smaller.

            DD z = pp.add(zeta(s, x + 2, pow.apply(x, 2, -s), c));

            DD za;
            double zb;
            // A single call to zeta uses many pow operations;
            // use a direct sum when zeta will use more.
            if (x - a > 2 * (c.getN() + 2)) {
                // Note: The difference (za - zb) incurs cancellation.
                // This should not be an issue as x in -(2, 1)
                // and the series is strongly converging, e.g.
                // zeta(2, 2)  = 0.6449
                // zeta(2, 30) = 0.0339
                // Significant cancellation (leading digits the same) is not possible.
                // Take care to change the sign of a provided result for the zeta method.
                za = pn.abs().add(zeta(s, 1 - x, pow.apply(-x, 1, -s), c));
                zb = zeta(s, 1 - a, pow.apply(-a, 1, -s), c);
                // Both terms are positive. Correct the sign for final addition.
                if (odd) {
                    za = za.negate();
                } else {
                    zb = -zb;
                }
            } else {
                // Sum terms in ascending order of magnitude
                // Using a double to track the iterations is fine as (a+n) is exact until > x.
                za = pn;
                zb = 0;
                // Instead of (a+k) use a+k = x+i with i in [a-x, 0) to use the extended precision power.
                for (int i = (int) (a - x); i < 0; i++) {
                    zb += pow.apply(x, i, -s);
                }
            }

            // Sum in magnitude order. Here z is positive.
            if (Math.abs(za.hi()) > z.hi()) {
                final DD tmp = za;
                za = z;
                z = tmp;
            }
            // za < z
            if (Math.abs(zb) > Math.abs(z.hi())) {
                return za.add(z).add(zb).hi();
            }
            // za,zb < z
            return za.add(zb).add(z).hi();
        }

        // Pure double implementation
        double d = pow.apply(x, x > -0.5 ? 0 : 1, -s);
        if (!Double.isFinite(d)) {
            return odd && x > -0.5 ? Double.NEGATIVE_INFINITY : Double.POSITIVE_INFINITY;
        }
        // Here the all other terms cannot overflow.
        // Add the other dominant term.
        double pn;
        double pp;
        if (x > -0.5) {
            pn = d;
            pp = pow.apply(x, 1, -s);
            d += pp;
        } else {
            pn = Math.pow(x, -s);
            pp = d;
            d += pn;
        }

        // Here the remaining series above and below zero are effectively both zeta
        // evaluations with zeta(s >= 2, a > 1). This is always < 2; any individual term x^-s < 1.
        // Exit early if remaining terms cannot be added.
        if (Math.abs(d) > 0x1p53) {
            // Limit of double arithmetic
            return d;
        }

        // x = a - ceil(a) : x in -(1, 0)
        // zeta(s, x + 1) + (-1)^s * [ zeta(s, -x) - zeta(s, 1 - a) ]
        // z + za + zb

        // We have the two largest power terms for each side.
        // The remaining terms are increasing smaller.

        double z = zeta(s, x + 1, pp, c);
        double za;
        double zb;
        // A single call to zeta uses many pow operations;
        // use a direct sum when zeta will use more.
        if (x - a > 2 * (c.getN() + 2)) {
            // Note: The difference (za - zb) incurs cancellation.
            // This should not be an issue as x in -(1, 0)
            // and the series is strongly converging, e.g.
            // zeta(2, 1)  = 1.6449
            // zeta(2, 2)  = 0.6449
            // zeta(2, 30) = 0.0339
            // Significant cancellation (leading digits the same) is not possible.
            // Take care to change the sign of a provided result for the zeta method.
            za = zeta(s, -x, Math.abs(pn), c);
            zb = zeta(s, 1 - a, pow.apply(-a, 1, -s), c);
            // Both terms are positive. Correct the sign for final addition.
            if (odd) {
                za = -za;
            } else {
                zb = -zb;
            }
        } else {
            // Sum terms in ascending order of magnitude
            // Using a double to track the iterations is fine as (a+n) is exact until > x.
            za = pn;
            zb = 0;
            // Instead of (a+k) use a+k = x+i with i in [a-x, 0) to use the extended precision power.
            for (int i = (int) (a - x); i < 0; i++) {
                zb += pow.apply(x, i, -s);
            }
        }

        // Sum in magnitude order. Here z is positive.
        if (Math.abs(za) > z) {
            final double tmp = za;
            za = z;
            z = tmp;
        }
        // za < z
        if (Math.abs(zb) > Math.abs(z)) {
            final double tmp = zb;
            zb = z;
            z = tmp;
        }
        // za,zb < z
        return DD.ofSum(za, zb).add(z).hi();
    }

    /** Path of the last call to {@link #zetaNegativeHybrid}: special case. Used for testing. */
    private static final int NEG_PATH_SPECIAL = 0;
    /** Path of the last call to {@link #zetaNegativeHybrid}: double precision. Used for testing. */
    private static final int NEG_PATH_DOUBLE = 1;
    /** Path of the last call to {@link #zetaNegativeHybrid}: double-double. Used for testing. */
    private static final int NEG_PATH_DD = 2;
    /** Path of the last call to {@link #zetaNegativeHybrid}. Used for testing. */
    private static int negativePath;
    /** Natural log of 2^1025: threshold for the overflow of the negative zeta result. */
    private static final double OVERFLOW_LOG = 1025 * Math.log(2);
    /**
     * Test if the last call to {@link #zetaNegativeHybrid} used double-double precision.
     * Used for testing.
     *
     * @return true if double-double was used
     */
    static boolean negativePathIsDD() {
        return negativePath == NEG_PATH_DD;
    }
    /** Estimated cancellation factor of the last call to {@link #zetaNegativeHybrid}
     * (odd s only; NaN otherwise). Used for testing. */
    private static double negativeFactor;
    /** Scaled evaluation decision: not used. */
    static final int NEG_SCALED_NONE = 0;
    /** Scaled evaluation decision: overflow (from the leading pair and the bound on the rest). */
    static final int NEG_SCALED_OVERFLOW = 1;
    /** Scaled evaluation decision: the rest is negligible (no zeta evaluations). */
    static final int NEG_SCALED_LEADING = 2;
    /** Scaled evaluation decision: the error of the leading pair alone exceeds the budget. */
    static final int NEG_SCALED_DOOMED = 3;
    /** Scaled evaluation decision: the result passed the error budget. */
    static final int NEG_SCALED_PASS = 4;
    /** Scaled evaluation decision: the result failed the error budget. */
    static final int NEG_SCALED_FAIL = 5;
    /** Maximum exponent of the scale for the leading pair when combined with the rest in
     * {@link #zetaNegativeDoubleScaled}: the pair (magnitude < 2) times 2^1000 cannot overflow. */
    private static final int SCALED_D_MAX = 1000;
    /** Relative threshold for a negligible rest in {@link #zetaNegativeDoubleScaled}. Below
     * the error budget: a dropped rest of 2^-53 of the result can change the rounding. */
    private static final double NEG_REST_NEGLIGIBLE = 0x1.0p-60;
    /** Joint pass: maximum |z| = s |log1p(delta)| for the expm1 form of a pair difference. */
    private static final double JOINT_Z = 1;
    /** Joint pass: maximum |z| for the double-double series form of the leading pair. */
    private static final double JOINT_Z0 = 0.5;
    /** Joint pass: maximum number of pairs. */
    private static final int JOINT_MAX_K = 30;
    /** Joint pass: maximum number of Euler-Maclaurin correction terms. */
    private static final int JOINT_M = 16;
    /** Joint pass: maximum number of negative terms {@code m = ceil(|a|)} for the truncated form
     * {@code zeta(s, a) = sum_{k<m} g(k) + zeta(s, u+m)} (0 to disable). Mutable for testing. */
    private static int jointTruncateM = 12;
    /** Joint pass: log of the relative threshold for a negligible remainder (2^-60). */
    private static final double JOINT_LOG_NEGLIGIBLE = -60 * Math.log(2);
    /** Exit k of the last call to {@link #zetaNegativeJoint} (-1: early exit). Used for testing. */
    private static int negativeJointK;
    /** Set if the last call to {@link #zetaNegativeJoint} used the series form for the leading pair. */
    private static boolean negativeJointExpm1;
    /** Set if the last call to {@link #zetaNegativeJoint} ended with the remainder bound. */
    private static boolean negativeJointRemainder;
    /** Set if the last call to {@link #zetaNegativeJoint} recomputed Z in double-double precision. */
    private static boolean negativeJointZdd;
    /** Z = zeta(s, 1-a), or zeta(s, u+m) for the truncated form, in double-double precision
     * computed by the last call to
     * {@link #zetaNegativeJoint} (fraction, or null), with the exponent
     * {@link #negativeJointZExp}. Reused by the double-double fallback. */
    private static DD negativeJointZ;
    /** Exponent of {@link #negativeJointZ}. */
    private static int negativeJointZExp;
    /**
     * Set the maximum number of negative terms for the truncated form of the joint pass.
     * Used for testing.
     *
     * @param m Maximum number of negative terms (0 to disable).
     * @see #zetaNegativeJointDD(int, double, int)
     */
    static void setJointTruncateM(int m) {
        jointTruncateM = m;
    }

    /** Decision of the last call to {@link #zetaNegativeDoubleScaled}. Used for testing. */
    private static int negativeScaled;

    /**
     * Options for the hybrid negative zeta implementation.
     */
    static final class NegativeContext {
        /** Default options. */
        static final NegativeContext DEFAULT = new NegativeContext(true, 1.2, 16, false, Double.POSITIVE_INFINITY, 0, false);
        /** Hybrid: leading terms in double-double precision and the scaled evaluation with an
         * error budget of 2^-53 of the result (before the final rounding). */
        static final NegativeContext HYBRID = DEFAULT.withLeading(true)
            .withMaxFactor(Double.POSITIVE_INFINITY).withBits(53);

        /** Set to true to use double precision for even s. */
        private final boolean evenDouble;
        /** Odd s: use double precision if the estimated cancellation factor is at most this
         * value (0 to never use double precision; infinity to always use it). */
        private final double maxFactor;
        /** Maximum number of negative terms (a+k)^-s to sum directly. Above this the
         * negative terms are computed using a difference of zeta functions. */
        private final int maxDirect;
        /** Set to true to compute the largest term each side of zero, {@code (1+x)^-s} and
         * {@code x^-s}, in double-double precision in the double precision path. */
        private final boolean leading;
        /** With the leading terms in double-double precision: accept the double precision
         * result if the magnitude of the parts computed in double precision is at most this
         * multiple of the result (infinity to always accept). */
        private final double maxRest;
        /** With the leading terms in double-double precision: if positive, use the scaled
         * evaluation with an error budget: accept the double precision result if the bound on
         * its error (before the final rounding) is at most {@code 2^-bits} of the result
         * ({@link #zetaNegativeDoubleScaled}). Replaces {@link #maxRest}. */
        private final double bits;
        /** Odd s with the scaled evaluation: use the joint pass over the pairs
         * {@code (u+k)^-s - (v+k)^-s} ({@link #zetaNegativeJoint}). */
        private final boolean joint;

        /**
         * @param evenDouble Use double precision for even s.
         * @param maxFactor Maximum cancellation factor for double precision (odd s).
         * @param maxDirect Maximum number of negative terms to sum directly.
         * @param leading Compute the largest terms in double-double precision.
         * @param maxRest Maximum magnitude of the double precision parts relative to the result.
         * @param bits Required precision of the scaled evaluation (0 to disable).
         * @param joint Odd s: use the joint pass.
         */
        NegativeContext(boolean evenDouble, double maxFactor, int maxDirect, boolean leading, double maxRest,
                        double bits, boolean joint) {
            this.joint = joint;
            this.bits = bits;
            this.maxRest = maxRest;
            this.leading = leading;
            this.evenDouble = evenDouble;
            this.maxFactor = maxFactor;
            this.maxDirect = maxDirect;
        }

        /**
         * @param f Maximum cancellation factor for double precision (odd s).
         * @return a new instance
         */
        NegativeContext withMaxFactor(double f) {
            return new NegativeContext(evenDouble, f, maxDirect, leading, maxRest, bits, joint);
        }

        /**
         * @param n Maximum number of negative terms to sum directly.
         * @return a new instance
         */
        NegativeContext withMaxDirect(int n) {
            return new NegativeContext(evenDouble, maxFactor, n, leading, maxRest, bits, joint);
        }

        /**
         * @param use Compute the largest terms in double-double precision.
         * @return a new instance
         */
        NegativeContext withLeading(boolean use) {
            return new NegativeContext(evenDouble, maxFactor, maxDirect, use, maxRest, bits, joint);
        }

        /**
         * @param t Maximum magnitude of the double precision parts relative to the result.
         * @return a new instance
         */
        NegativeContext withMaxRest(double t) {
            return new NegativeContext(evenDouble, maxFactor, maxDirect, leading, t, bits, joint);
        }

        /**
         * @param b Required precision of the scaled evaluation (0 to disable).
         * @return a new instance
         */
        NegativeContext withBits(double b) {
            return new NegativeContext(evenDouble, maxFactor, maxDirect, leading, maxRest, b, joint);
        }

        /**
         * @param use Odd s: use the joint pass (with the scaled evaluation).
         * @return a new instance
         */
        NegativeContext withJoint(boolean use) {
            return new NegativeContext(evenDouble, maxFactor, maxDirect, leading, maxRest, bits, use);
        }

        @Override
        public String toString() {
            return (evenDouble ? "even=double" : "even=DD") + " odd F<=" + maxFactor + " direct<=" + maxDirect +
                (leading ? " leading=DD" : "") +
                (bits > 0 ? " bits=" + bits + (joint ? " joint" : "") : maxRest < Double.POSITIVE_INFINITY ? " rest<=" + maxRest : "");
        }
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)} when {@code a} is
     * negative. Uses double precision where there is little cancellation, otherwise
     * double-double arithmetic ({@link #zetaNegativeDD(int, double)}).
     *
     * <p>With {@code u = a - floor(a)} in {@code (0, 1)}:
     *
     * <pre>
     * zeta(s, a) = C_s(u) - (-1)^s zeta(s, 1-a)
     * C_s(u) = sum_{n in Z} (u+n)^-s = zeta(s, u) + (-1)^s zeta(s, 1-u)
     * </pre>
     *
     * <p>For even s all terms of {@code C_s} are positive and {@code C_s(u) >= pi^2} while
     * {@code zeta(s, 1-a) <= zeta(2, 2) < 0.65}: there is no significant cancellation. For odd
     * s the terms of {@code C_s} cancel when {@code u} is close to 1/2 and the result cancels
     * close to a root. The cancellation factor of the two largest terms {@code p = u^-s} and
     * {@code q = (1-u)^-s} is {@code (p + q) / |p - q| = coth(s |ln(u / (1-u))| / 2)}. The
     * root zone is inside the zone where this factor is large.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     *
     * <p>Comparison with production ({@link HurwitzZeta}): production matches
     * {@code NegativeContext.HYBRID.withJoint(true)} with these changes: even s returns the
     * double precision result ({@link #zetaNegativeDoubleScaled} never fails for even s);
     * the double-double Z of a failed joint pass is passed to the fallback directly (no
     * static fields); and the methods omit unreachable branches (see each method).
     *
     * @param s Argument {@code s > 1} and integer
     * @param a Argument {@code a < 0}
     * @param nc Options.
     * @return zeta(s, a)
     */
    static double zetaNegativeHybrid(int s, double a, NegativeContext nc) {
        negativePath = NEG_PATH_SPECIAL;
        negativeFactor = Double.NaN;
        negativeScaled = NEG_SCALED_NONE;
        negativeJointZ = null;
        final double ca = Math.ceil(a);
        final boolean odd = (s & 1) == 1;
        if (ca == a) {
            // Pole of order s, as HurwitzZeta.value.
            if (a == 0) {
                // a = -0.0: the sign of zero selects the side of the pole (odd s: -infinity)
                return Math.pow(a, -s);
            }
            // Negative integer. Even s tends to +infinity from either side.
            // Odd s tends to +/-infinity from above/below: undefined at the pole.
            return odd ? Double.NaN : Double.POSITIVE_INFINITY;
        }
        // x = a - ceil(a) in (-1, 0); u = 1 + x
        final double x = a - ca;
        // Intentional float comparison
        if (odd && x == -0.5) {
            // Total cancellation of C_s: zeta(s, 1-a). 1 - a is exact (half-integer a).
            negativePath = NEG_PATH_DOUBLE;
            return HurwitzZeta.zetaImp(s, 1 - a);
        }
        // Overflow for any non half-integer a when s >= 1067 (see zetaNegativeDD).
        // The dominant term is for x or 1+x closest to zero.
        if (s >= 1067) {
            return odd && x > -0.5 ? Double.NEGATIVE_INFINITY : Double.POSITIVE_INFINITY;
        }
        // Overflow: the two largest terms are p = u^-s and q = (-1)^s (1-u)^-s with
        // u = 1 + x (estimate only) and 1 - u = -x (exact). All other terms of the result have
        // a magnitude below 4. Let m = max(|p|, |q|). Even s: the result is above m.
        // Odd s (opposite signs): if min/max <= 1/2 the result magnitude is above m/2 - 4.
        // Return infinity if this is above 2^1025 (margin for the log estimate).
        final double lu = Math.log1p(x);
        final double lv = Math.log(-x);
        final double logM = -s * Math.min(lu, lv);
        if (logM > OVERFLOW_LOG) {
            if (!odd) {
                return Double.POSITIVE_INFINITY;
            }
            // log(min/max) = -s |lu - lv| <= -ln(2)
            if (s * Math.abs(lu - lv) >= LN2 && logM - LN2 > OVERFLOW_LOG) {
                // Sign of the dominant term: u^-s > 0 if u < 1 - u
                return lu < lv ? Double.POSITIVE_INFINITY : Double.NEGATIVE_INFINITY;
            }
        }
        final boolean useDouble;
        if (odd) {
            // Cancellation factor of the two largest terms. u may be inexact (estimate only).
            final double f = 1 / Math.tanh(0.5 * s * Math.abs(Math.log((1 + x) / -x)));
            negativeFactor = f;
            useDouble = f <= nc.maxFactor;
        } else {
            useDouble = nc.evenDouble;
        }
        if (useDouble) {
            final double r;
            if (!nc.leading) {
                r = zetaNegativeDouble(s, a, x, ca, odd, nc.maxDirect);
            } else if (nc.bits > 0 && nc.joint && odd) {
                r = zetaNegativeJoint(s, a, x, nc.bits);
            } else if (nc.bits > 0) {
                r = zetaNegativeDoubleScaled(s, a, x, ca, nc.maxDirect, nc.bits);
            } else {
                r = zetaNegativeDoubleLeading(s, a, x, ca, odd, nc.maxDirect, nc.maxRest);
            }
            // NaN when infinite terms cancel
            if (!Double.isNaN(r)) {
                negativePath = NEG_PATH_DOUBLE;
                return r;
            }
        }
        negativePath = NEG_PATH_DD;
        if (odd && nc.bits > 0 && nc.joint) {
            // Double-double joint pass; reuse Z from the failed double joint pass
            return zetaNegativeJointDD(s, a, JOINT_DD_K, negativeJointZ, negativeJointZExp);
        }
        return zetaNegativeDD(s, a);
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)} when {@code a} is
     * negative using double precision evaluations of zeta for positive arguments.
     *
     * <pre>
     * zeta(s, a) = sum_{k=0}^{-ca} (a+k)^-s + zeta(s, 1+x)
     * sum_{k=0}^{-ca} (a+k)^-s = (-1)^s [zeta(s, -x) - zeta(s, 1-a)]
     * </pre>
     *
     * @param s Argument {@code s > 1} and integer
     * @param a Argument {@code a < 0}
     * @param x {@code a - ceil(a)}
     * @param ca {@code ceil(a)}
     * @param odd Set to true if s is odd
     * @param maxDirect Maximum number of negative terms to sum directly
     * @return zeta(s, a)
     */
    private static double zetaNegativeDouble(int s, double a, double x, double ca, boolean odd,
                                             int maxDirect) {
        // Positive side: zeta(s, 1+x).
        // 1 + x is inexact only if x > -0.5 has bits below 2^-53 (a in (-0.5, 0)).
        // Then use the exact base for (1+x)^-s and zeta(s, 2+x): its share of the result is
        // small so the error from rounding 2+x is negligible.
        final double u = 1 + x;
        DD sum;
        if (u - 1 == x) {
            sum = DD.of(HurwitzZeta.zetaImp(s, u));
        } else {
            sum = DD.of(HurwitzZeta.extPowxpn(x, 1, -s)).add(HurwitzZeta.zetaImp(s, 2 + x));
        }
        // Negative side: (a+k)^-s for k in [0, -ca]. a + k is exact.
        if (1 - ca <= maxDirect) {
            for (double t = a; t < 0; t += 1) {
                sum = sum.add(Math.pow(t, -s));
            }
        } else {
            // (-1)^s [zeta(s, -x) - zeta(s, 1-a)]. -x is exact; 1 - a may be rounded
            // but zeta(s, 1-a) <= zeta(s, 2) is a small share of the result.
            double za = HurwitzZeta.zetaImp(s, -x);
            double zb = HurwitzZeta.zetaImp(s, 1 - a);
            if (odd) {
                za = -za;
            } else {
                zb = -zb;
            }
            sum = sum.add(za).add(zb);
        }
        return sum.hi();
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)} when {@code a} is
     * negative using double precision evaluations of zeta for positive arguments, and the
     * largest term each side of zero in double-double precision.
     *
     * <pre>
     * zeta(s, a) = sum_{k=0}^{-ca} (a+k)^-s + (1+x)^-s + zeta(s, 2+x)
     * sum_{k=0}^{-ca} (a+k)^-s = x^-s + (-1)^s [zeta(s, 1-x) - zeta(s, 1-a)]
     * </pre>
     *
     * <p>The two largest terms {@code (1+x)^-s} and {@code x^-s} cancel when s is odd and
     * {@code x} is close to -1/2. Their sum is exact to double-double precision.
     *
     * @param s Argument {@code s > 1} and integer
     * @param a Argument {@code a < 0}
     * @param x {@code a - ceil(a)}
     * @param ca {@code ceil(a)}
     * @param odd Set to true if s is odd
     * @param maxDirect Maximum number of negative terms to sum directly
     * @param maxRest Maximum magnitude of the double precision parts relative to the result
     * @return zeta(s, a); or NaN if the largest terms overflow or the result fails the
     * error check
     */
    private static double zetaNegativeDoubleLeading(int s, double a, double x, double ca, boolean odd,
                                                    int maxDirect, double maxRest) {
        // Largest terms (1+x)^-s and x^-s in double-double precision
        final DD pp = ddPow(DD.ofSum(1, x), -s);
        final DD pn = ddPow(DD.of(x), -s);
        if (pp == null || pn == null) {
            return Double.NaN;
        }
        DD sum = pp.add(pn);
        // Remaining positive side: zeta(s, 2+x). 2 + x is exact unless a in (-1, 0)
        // has bits below 2^-52. The round-off e is amplified by s in zeta and by the
        // cancellation of the result (e.g. s = 21, a = -0.5 + 4.2e-12: 2.4 ulp).
        // First order correction: zeta(s, b + e) = zeta(s, b) - s e zeta(s+1, b) + O(e^2).
        final double b = 2 + x;
        final double z2 = HurwitzZeta.zetaImp(s, b);
        sum = sum.add(z2);
        final double e = DD.ofSum(2, x).lo();
        if (e != 0) {
            sum = sum.add(-s * e * HurwitzZeta.zetaImp(s + 1, b));
        }
        // Magnitude of the parts computed in double precision
        double rest = z2;
        // Remaining negative side: (a+k)^-s for k in [0, -ca), i.e. excluding x.
        if (-ca <= maxDirect) {
            for (double t = a; t < x; t += 1) {
                final double p = Math.pow(t, -s);
                sum = sum.add(p);
                rest += Math.abs(p);
            }
        } else {
            // (-1)^s [zeta(s, 1-x) - zeta(s, 1-a)]. 1 - x is exact for |a| >= 1;
            // 1 - a may be rounded but zeta(s, 1-a) <= zeta(s, 2) is a small share.
            double za = HurwitzZeta.zetaImp(s, 1 - x);
            double zb = HurwitzZeta.zetaImp(s, 1 - a);
            if (odd) {
                za = -za;
            } else {
                zb = -zb;
            }
            sum = sum.add(za).add(zb);
            rest += Math.abs(za) + Math.abs(zb);
        }
        final double r = sum.hi();
        // Error check: each double precision part has an error of ~1.5 ulp; the largest
        // terms using DD.pow have a relative error of ~16 s eps with eps = 2^-106.
        // Scale the error of the largest terms to the 1.5 ulp (2^-53) of the double parts.
        // The factor (< 1) is applied first: the terms can be close to overflow.
        final double k = s * (16 / 1.5) * 0x1.0p-53;
        final double lead = Math.abs(pp.hi()) * k + Math.abs(pn.hi()) * k;
        if (!(rest + lead <= maxRest * Math.abs(r))) {
            return Double.NaN;
        }
        return r;
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)} when {@code a} is
     * negative using double precision with the largest term each side of zero in
     * double-double precision, with an error budget.
     *
     * <p>With {@code x = a - ceil(a)} in {@code (-1, 0)} the result is {@code r = D + R} with
     * the leading pair {@code D = (1+x)^-s + x^-s} and the rest {@code R}: the remaining
     * positive terms {@code zeta(s, 2+x)} and the remaining negative terms (a direct sum, or
     * {@code (-1)^s [zeta(s, 1-x) - zeta(s, 1-a)]}).
     *
     * <p>The leading terms are computed as fractions and exponents ({@link DD#pow(int, long[])})
     * and combined at a common scale {@code 2^e}: there is no overflow. The rest is computed
     * in absolute units ({@code |R| < 8}). The bound on the absolute error is:
     *
     * <ul>
     * <li>leading pair (lead, units of {@code 2^e}): {@code 16 s eps} of each term (the
     * documented bound of {@link DD#pow(int, long[])}, eps = {@code 2^-106}) and
     * {@code 2 eps} of the larger term for the addition;
     * <li>each part computed in double precision: {@code 2^-51} (less than 2 ulp) of its
     * magnitude plus {@code 2^-1073} (a sub-normal part); {@code zeta(s, 1-a)} with
     * {@code 1-a} rounded: also {@code s 2^-53}.
     * </ul>
     *
     * <p>{@code D} and {@code R} are added at the scale {@code 2^k}, {@code k = max(0, e - 1000)}:
     * usually {@code k = 0} and only {@code D} is scaled; for {@code k > 0} the scaling of
     * {@code R} adds {@code 2^-1073} (units of {@code 2^k}).
     *
     * <p>The magnitude of the rest is bounded before any zeta evaluation using the distance
     * {@code d = min(1+x, -x)} to the nearest integer: each side is at most
     * {@code (1+d)^-s (1 + (1+d)/(s-1))} and the zeta difference has two such parts, so
     * {@code |R| <= Rb = 4 (1+d)^-s (1 + (1+d)/(s-1))}. Decisions:
     *
     * <ol>
     * <li>Overflow: {@code |D| - Rb - lead >= 2^1024}: infinity with the sign of {@code D}.
     * <li>Negligible rest: {@code Rb + lead <= 2^-60 (|D| - Rb - lead)}: return {@code D}
     * (no zeta evaluations).
     * <li>Doomed: {@code lead > 2^-bits (|D| + Rb + lead)}: return NaN (use double-double).
     * <li>Otherwise compute the rest and accept the result if the error bound is at most
     * {@code 2^-bits |r|}; else return NaN.
     * </ol>
     *
     * <p>The decision is recorded in {@link #negativeScaled}.
     *
     * <p>Comparison with production ({@link HurwitzZeta}): production uses this method for
     * even s only and omits: the doomed exit and the error budget (the rest is at most ~0.19
     * of the result and the check never fails for even s); the test {@code lo > 0} (always
     * true for even s); and the scaling of the rest at {@code 2^k} ({@code e > 1000} always
     * uses the negligible rest exit). Odd s branches are removed.
     *
     * @param s Argument s (integer).
     * @param a Argument a.
     * @param x Fractional part {@code a - ceil(a)} in (-1, 0).
     * @param ca Ceiling of a.
     * @param maxDirect Maximum number of negative terms to sum directly.
     * @param bits Required precision of the result (before the final rounding).
     * @return zeta(s, a), or NaN if the precision is not achieved
     */
    private static double zetaNegativeDoubleScaled(int s, double a, double x, double ca,
                                                   int maxDirect, double bits) {
        // Largest terms each side of zero: (1+x)^-s = fp 2^ep and x^-s = fn 2^en.
        // 1 + x is exact as a double-double.
        final long[] exp = {0};
        final DD fp = DD.ofSum(1, x).pow(-s, exp);
        final long ep = exp[0];
        final DD fn = DD.of(x).pow(-s, exp);
        final long en = exp[0];
        // Common scale 2^e. Both terms have a magnitude above 1 (|1+x|, |x| < 1) so e >= 1.
        final int e = (int) Math.max(ep, en);
        final DD p = fp.scalb((int) (ep - e));
        final DD n = fn.scalb((int) (en - e));
        final DD d = p.add(n);
        final double ap = Math.abs(p.hi());
        final double an = Math.abs(n.hi());
        // Error of the leading pair (units of 2^e)
        final double lead = (16.0 * s * (ap + an) + 2 * Math.max(ap, an)) * 0x1.0p-106;
        // Bound on the magnitude of the rest (units of 2^e). Computed in logs (no underflow
        // to a misleading value; exp underflows to 0 when negligible).
        final double dist = Math.min(1 + x, -x);
        final double rb = Math.exp(Math.log(4) - s * Math.log1p(dist) + Math.log1p((1 + dist) / (s - 1)) -
            e * LN2);
        final double eps = Math.pow(2, -bits);
        final double ad = Math.abs(d.hi());
        // Lower bound on |r| / 2^e
        final double lo = ad - rb - lead;
        // 1. Overflow: the result rounds to infinity if |r| >= 2^1024 (1 - 2^-54).
        // Margin 2^-50 for the rounding of lo.
        if (lo > 0 && Math.scalb(lo * (1 - 0x1.0p-50), e) == Double.POSITIVE_INFINITY) {
            negativeScaled = NEG_SCALED_OVERFLOW;
            return d.hi() > 0 ? Double.POSITIVE_INFINITY : Double.NEGATIVE_INFINITY;
        }
        // 2. Negligible rest
        if (rb + lead <= NEG_REST_NEGLIGIBLE * lo) {
            negativeScaled = NEG_SCALED_LEADING;
            return Math.scalb(d.hi(), e);
        }
        // 3. Doomed: the leading pair alone cannot achieve the precision
        if (lead > eps * (ad + rb + lead)) {
            negativeScaled = NEG_SCALED_DOOMED;
            return Double.NaN;
        }
        // 4. Compute the rest R in absolute units (|R| < 8: no overflow; parts may be
        // sub-normal or zero, covered by an absolute error term).
        // Remaining positive side: zeta(s, 2+x). 2 + x is exact unless a in (-1, 0)
        // has bits below 2^-52. First order correction for the round-off e2:
        // zeta(s, b + e2) = zeta(s, b) - s e2 zeta(s+1, b) + O(e2^2).
        final double b = 2 + x;
        final double z2 = HurwitzZeta.zetaImp(s, b);
        DD rest = DD.of(z2);
        // Magnitude of the parts computed in double precision, and their count
        double mag = z2;
        int parts = 1;
        final double e2 = DD.ofSum(2, x).lo();
        if (e2 != 0) {
            final double c = -s * e2 * HurwitzZeta.zetaImp(s + 1, b);
            rest = rest.add(c);
            mag += Math.abs(c);
            parts++;
        }
        double zbMag = 0;
        // Remaining negative side: (a+k)^-s for k in [0, -ca), i.e. excluding x.
        if (-ca <= maxDirect) {
            for (double t = a; t < x; t += 1) {
                final double q = Math.pow(t, -s);
                rest = rest.add(q);
                mag += Math.abs(q);
                parts++;
            }
        } else {
            // (-1)^s [zeta(s, 1-x) - zeta(s, 1-a)]. 1 - x is exact for |a| >= 1.
            double za = HurwitzZeta.zetaImp(s, 1 - x);
            double zb = HurwitzZeta.zetaImp(s, 1 - a);
            if ((s & 1) == 1) {
                za = -za;
            } else {
                zb = -zb;
            }
            rest = rest.add(za).add(zb);
            mag += Math.abs(za) + Math.abs(zb);
            zbMag = Math.abs(zb);
            parts += 2;
        }
        // Error of the parts (absolute units): relative bound plus 2^-1073 (2 ulp of a
        // sub-normal) per part.
        double err = mag * 0x1.0p-51 + zbMag * s * 0x1.0p-53 + parts * 0x1.0p-1073;
        // Combine D 2^e and R at the scale 2^k, k = max(0, e - SCALED_D_MAX):
        // D 2^(e-k) <= 2^(SCALED_D_MAX+1) cannot overflow. Usually k = 0 (no scaling of R).
        // For k > 0 scaling R down adds at most 2 ulp of a sub-normal (hi and lo parts).
        final int k = Math.max(0, e - SCALED_D_MAX);
        final int sc = e - k;
        if (k != 0) {
            rest = rest.scalb(-k);
            err = Math.scalb(err, -k) + 0x1.0p-1073;
        }
        final double r = d.scalb(sc).add(rest).hi();
        err += Math.scalb(lead, sc);
        if (err <= eps * Math.abs(r)) {
            negativeScaled = NEG_SCALED_PASS;
            // Exact scaling for k > 0: the result is not sub-normal (a is not a
            // half-integer). Overflow rounds to infinity.
            return k == 0 ? r : Math.scalb(r, k);
        }
        negativeScaled = NEG_SCALED_FAIL;
        return Double.NaN;
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)} for odd {@code s} when
     * {@code a} is negative using a joint pass over the pairs of terms either side of zero.
     *
     * <p>With {@code x = a - ceil(a)} in {@code (-1, 0)}, {@code u = 1 + x} and {@code v = -x}:
     *
     * <pre>
     * zeta(s, a) = C + Z
     * C = zeta(s, u) - zeta(s, v) = sum_{k>=0} g(k),  g(k) = (u+k)^-s - (v+k)^-s
     * Z = zeta(s, 1-a)
     * </pre>
     *
     * <p>All {@code g(k)} have the sign of {@code v - u}: the sum {@code C} has no cancellation.
     * Each pair is computed without cancellation as
     * {@code g(k) = (v+k)^-s expm1(-s log1p(delta))} with {@code delta = (u - v) / (v + k)} and
     * {@code u - v = 1 + 2x} (exact). The form is used if {@code |s log1p(delta)| <= 1}; otherwise
     * the two powers are subtracted (their ratio exceeds e).
     *
     * <ul>
     * <li>The leading pair {@code g(0)} is computed in double-double precision as a fraction and
     * exponent (no overflow); the expm1 and log1p functions use series if
     * {@code |s log1p(delta)| <= 0.5}.
     * <li>The pairs {@code k >= 1} are summed in double precision until a remainder bound is
     * negligible, or the Euler-Maclaurin tail of {@code g} at {@code k} converges. The tail
     * terms are differences of powers using the same form.
     * <li>{@code Z} is computed in double precision. If the result fails the error budget only
     * because of the error of {@code Z}, {@code Z} is recomputed in double-double precision
     * (exact argument) and the budget checked again.
     * <li>Truncated form: if the number of negative terms {@code m = ceil(|a|)} is at most
     * {@code jointTruncateM}, only the pairs {@code k < m} are summed (no tail) and
     * {@code Z = zeta(s, u+m)} (the positive terms without a partner). The double-double
     * fallback uses the same rule, so it can reuse a recomputed {@code Z}.
     * </ul>
     *
     * <p>The decisions and the error budget follow {@link #zetaNegativeDoubleScaled}; the
     * remaining cancellation is between {@code C} and {@code Z} (near a root).
     *
     * <p>Comparison with production ({@link HurwitzZeta}): production omits the doomed exit
     * (the error of the leading pair is below 2^-89 of {@code |g(0)|}); the scaling at
     * {@code 2^k} ({@code e > 1000} always uses the negligible rest exit); and the loop bound
     * of the tail terms (the {@code j > JOINT_M} exit ends the loop). The double-double Z is
     * returned in an argument (no static fields). Results are identical.
     *
     * @param s Argument s (odd integer).
     * @param a Argument a.
     * @param x Fractional part {@code a - ceil(a)} in (-1, 0); not -0.5.
     * @param bits Required precision of the result (before the final rounding).
     * @return zeta(s, a), or NaN if the precision is not achieved
     */
    private static double zetaNegativeJoint(int s, double a, double x, double bits) {
        negativeJointK = -1;
        negativeJointExpm1 = false;
        negativeJointRemainder = false;
        negativeJointZdd = false;
        negativeJointZ = null;
        final double v = -x;
        // u - v = 1 + 2x (exact as a double-double)
        final DD w = DD.ofSum(1, 2 * x);
        final long[] exp = {0};
        final DD fv = DD.of(v).pow(-s, exp);
        final long ev = exp[0];
        // Leading pair g(0) = u^-s - v^-s = d 2^e
        final DD delta0 = w.divide(v);
        final double z0 = -s * Math.log1p(delta0.hi());
        final int e;
        final DD d;
        final double lead;
        if (Math.abs(z0) <= JOINT_Z0) {
            negativeJointExpm1 = true;
            e = (int) ev;
            d = fv.multiply(expm1Small(log1pSmall(delta0).multiply(-s)));
            // DD.pow error 16 s eps; the series, products and the quotient a few eps (margin 16 eps)
            lead = (16.0 * s + 16) * 0x1.0p-106 * Math.abs(d.hi());
        } else {
            final DD fu = DD.ofSum(1, x).pow(-s, exp);
            final long eu = exp[0];
            e = (int) Math.max(eu, ev);
            final DD p = fu.scalb((int) (eu - e));
            final DD n = fv.scalb((int) (ev - e));
            d = p.subtract(n);
            final double ap = Math.abs(p.hi());
            final double an = Math.abs(n.hi());
            lead = (16.0 * s * (ap + an) + 2 * Math.max(ap, an)) * 0x1.0p-106;
        }
        // Exits as zetaNegativeDoubleScaled
        final double ad = Math.abs(d.hi());
        final double dist = Math.min(1 + x, v);
        final double rb = Math.exp(Math.log(4) - s * Math.log1p(dist) + Math.log1p((1 + dist) / (s - 1)) -
            e * LN2);
        final double eps = Math.pow(2, -bits);
        final double lo = ad - rb - lead;
        if (lo > 0 && Math.scalb(lo * (1 - 0x1.0p-50), e) == Double.POSITIVE_INFINITY) {
            negativeScaled = NEG_SCALED_OVERFLOW;
            return d.hi() > 0 ? Double.POSITIVE_INFINITY : Double.NEGATIVE_INFINITY;
        }
        if (rb + lead <= NEG_REST_NEGLIGIBLE * lo) {
            negativeScaled = NEG_SCALED_LEADING;
            return Math.scalb(d.hi(), e);
        }
        if (lead > eps * (ad + rb + lead)) {
            negativeScaled = NEG_SCALED_DOOMED;
            return Double.NaN;
        }

        // Joint pass over the pairs k >= 1 (absolute units).
        // |C| >= |g(0)|: all pairs have the same sign.
        final double logC = Math.log(ad) + e * LN2;
        final double wh = w.hi();
        final double logW = Math.log(Math.abs(wh));
        // Convergence threshold for the Euler-Maclaurin terms (may be infinite)
        final double thr = Math.scalb(ad * 0x1.0p-56, e);
        DD rest = DD.ZERO;
        // Error bound of the rest and count of parts (each may be sub-normal)
        double err = 0;
        int parts = 0;
        // Truncated form: pairs k < m, then Z = zeta(s, u+m)
        final double nm = 1 - Math.ceil(a);
        final boolean truncated = nm <= jointTruncateM;
        final int kMax = truncated ? (int) nm - 1 : Integer.MAX_VALUE;
        for (int k = 1;; k++) {
            if (k > kMax) {
                negativeJointK = k;
                break;
            }
            if (k > JOINT_MAX_K) {
                negativeJointK = k;
                negativeScaled = NEG_SCALED_FAIL;
                return Double.NaN;
            }
            // Remainder bound on sum_{j>=k} |g(j)| with m = min(u, v) + k. Mean value theorem:
            // |g(j)| = s |u - v| xi^(-s-1), xi >= m + j - k, so the sum <= |u - v| m^-s (s/m + 1).
            // Also each side: sum <= 2 m^-s (1 + m/(s-1)).
            final double m = dist + k;
            final double logRem = -s * Math.log(m) + Math.min(logW + Math.log1p(s / m),
                                                         LN2 + Math.log1p(m / (s - 1)));
            if (logRem < logC + JOINT_LOG_NEGLIGIBLE) {
                negativeJointRemainder = true;
                negativeJointK = k;
                err += Math.exp(logRem);
                break;
            }
            // Pair at k: y = v + k, t = u + k (rounded; the powers use the exact sums)
            final double y = v + k;
            final double t = (k + 1) + x;
            final double yp = HurwitzZeta.extPowxpn(v, k, -s);
            final double sl = s * Math.log1p(wh / y);
            final double l = sl / s;
            final boolean useExpm1 = Math.abs(sl) <= JOINT_Z;
            final double tp = useExpm1 ? 0 : HurwitzZeta.extPowxpn(x, k + 1, -s);
            final double g = jointDiff(s, l, yp, tp, useExpm1);
            parts++;
            if (truncated) {
                rest = rest.add(g);
                err += Math.abs(g) * 0x1.0p-49;
                continue;
            }
            // Euler-Maclaurin tail of g at k: I + g(k)/2 + sum_j F_j (s)_(2j-1) D(s+2j-1)
            // with D(p) = (u+k)^-p - (v+k)^-p and I = D(s-1) / (s-1).
            final double iy = 1 / y;
            final double it = 1 / t;
            final double iy2 = iy * iy;
            final double it2 = it * it;
            double ypj = yp * iy;
            double tpj = tp * it;
            double q = s;
            double bsum = 0;
            double berr = 0;
            double prev = Double.POSITIVE_INFINITY;
            double stop = -1;
            for (int j = 1; j <= JOINT_M + 1; j++) {
                final int p = s + 2 * j - 1;
                final double c = F[j - 1] * q * jointDiff(p, l, ypj, tpj, useExpm1);
                final double ac = Math.abs(c);
                if (ac <= thr) {
                    stop = ac;
                    break;
                }
                if (ac >= prev || j > JOINT_M) {
                    break;
                }
                prev = ac;
                bsum += c;
                berr += ac * (16 + 8 * j + Math.abs(p * l)) * 0x1.0p-53;
                ypj *= iy2;
                tpj *= it2;
                q *= (double) p * (p + 1);
            }
            if (stop >= 0) {
                // Converged
                final double di = jointDiff(s - 1, l, yp * y, tp * t, useExpm1) / (s - 1);
                rest = rest.add(di).add(0.5 * g).add(bsum);
                err += (Math.abs(di) + 0.5 * Math.abs(g)) * 0x1.0p-48 + berr + 2 * stop +
                    Math.abs(bsum) * 0x1.0p-52;
                parts += 2;
                negativeJointK = k;
                break;
            }
            rest = rest.add(g);
            err += Math.abs(g) * 0x1.0p-49;
        }
        // Z = zeta(s, 1-a), or zeta(s, u+m) with u+m = (1+m)+x; the argument may be rounded
        final DD za = truncated ? DD.ofSum(1 + nm, x) : DD.ofDifference(1, a);
        final double z = HurwitzZeta.zetaImp(s, za.hi());
        double errZ = z * 0x1.0p-51;
        if (za.lo() != 0) {
            errZ += s * 0x1.0p-53 * z;
        }
        // Parts: the pairs plus Z
        err += (parts + 1) * 0x1.0p-1073;
        // Combine as zetaNegativeDoubleScaled at the scale 2^k
        final int k = Math.max(0, e - SCALED_D_MAX);
        final int sc = e - k;
        final DD dk = d.scalb(sc);
        final double leadK = Math.scalb(lead, sc);
        DD restK = rest;
        double errK = err;
        if (k != 0) {
            restK = rest.scalb(-k);
            errK = Math.scalb(err, -k) + 0x1.0p-1073;
        }
        // Sum without Z (exact scaling of the pairs, error terms are bounds)
        final DD c = dk.add(restK);
        final double r = c.add(Math.scalb(z, -k)).hi();
        if (errK + leadK + Math.scalb(errZ, -k) <= eps * Math.abs(r)) {
            negativeScaled = NEG_SCALED_PASS;
            return k == 0 ? r : Math.scalb(r, k);
        }
        // Z in double-double precision if the error without Z is within the budget.
        // |r| is not known before Z is recomputed: use the estimate less the error of Z.
        final double errC = errK + leadK;
        if (errC <= eps * (Math.abs(r) + Math.scalb(errZ, -k))) {
            negativeJointZdd = true;
            final int[] ez = {0};
            final DD zd = zeta(s, za, null, ez, Context.DD_DOUBLE_DOUBLE);
            negativeJointZ = zd;
            negativeJointZExp = ez[0];
            // Scaled to 2^k; the DD zeta error is ~2 eps (margin 2^-100 relative)
            final DD zk = zd.scalb(ez[0] - k);
            final double r2 = c.add(zk).hi();
            if (errC + Math.abs(zk.hi()) * 0x1.0p-100 + 0x1.0p-1073 <= eps * Math.abs(r2)) {
                negativeScaled = NEG_SCALED_PASS;
                return k == 0 ? r2 : Math.scalb(r2, k);
            }
        }
        negativeScaled = NEG_SCALED_FAIL;
        return Double.NaN;
    }

    /**
     * Compute the difference {@code (u+k)^-p - (v+k)^-p} given {@code l = log1p((u - v) / (v + k))}
     * and the powers {@code yp = (v+k)^-p} and {@code tp = (u+k)^-p} (unused with expm1).
     *
     * @param p Power.
     * @param l Log of the ratio {@code (u+k) / (v+k)}.
     * @param yp Power {@code (v+k)^-p}.
     * @param tp Power {@code (u+k)^-p}.
     * @param useExpm1 Use {@code yp expm1(-p l)}.
     * @return the difference
     */
    private static double jointDiff(int p, double l, double yp, double tp, boolean useExpm1) {
        return useExpm1 ? yp * Math.expm1(-p * l) : tp - yp;
    }

    /** Exit k of the last call to {@link #zetaNegativeJointDD} (the tail position, or the k of
     * the remainder exit). Used for testing. */
    private static int negativeJointDDK;
    /** Number of Euler-Maclaurin tail terms used in the last call to
     * {@link #zetaNegativeJointDD}. Used for testing. */
    private static int negativeJointDDTail;
    /** Set if the tail of the last call to {@link #zetaNegativeJointDD} did not converge.
     * Used for testing. */
    private static boolean negativeJointDDForced;
    /** Set if the last call to {@link #zetaNegativeJointDD} ended with the remainder bound.
     * Used for testing. */
    private static boolean negativeJointDDRemainder;
    /** Maximum size of the shared atanh coefficient list (diagnostic). */
    private static int negativeJointDDMaxD;
    /** Minimum magnitude of a shared atanh coefficient (diagnostic). */
    private static double negativeJointDDMinD = Double.POSITIVE_INFINITY;
    /** Tail position K of the double-double joint pass fallback. */
    private static final int JOINT_DD_K = 12;
    /** Relative stop for the double-double joint pass (series, tail and remainder). */
    private static final double JOINT_DD_EPS = 0x1.0p-110;

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)} when {@code a} is
     * negative and {@code s} is odd using a joint pass in double-double precision.
     *
     * <p>With {@code x = a - ceil(a)} in {@code (-1, 0)}, {@code u = 1 + x}, {@code v = -x} and
     * {@code d = u - v = 1 + 2x}:
     *
     * <pre>
     * zeta(s, a) = C + Z
     * C = sum_{k>=0} g(k),  g(k) = (u+k)^-s - (v+k)^-s = (v+k)^-s expm1(-s L(k))
     * L(k) = log1p(d / (v+k)) = 2 atanh(d / (2k+1))      (u + v = 1)
     *      = 2 sum_j D_j (2k+1)^-(2j+1),  D_j = d^(2j+1) / (2j+1)
     * Z = zeta(s, 1-a)
     * </pre>
     *
     * <p>The coefficients {@code D_j} are shared by all pairs: each pair uses one double-double
     * power and the series in {@code 1 / (2k+1)}. If {@code |s L(k)| > 0.5} the pair is the
     * difference of two powers (ratio above e^0.5: little cancellation).
     *
     * <p>The pairs {@code k < K} are summed; then the Euler-Maclaurin tail of {@code g} at
     * {@code K}: {@code I + g(K)/2 + sum_j F_j (s)_(2j-1) D(s+2j-1)} with
     * {@code D(p) = (v+K)^-p E(p)}, {@code E(p) = expm1(-p L(K))} and {@code I = D(s-1)/(s-1)}.
     * {@code E(p+2) = E(p) + E(2) + E(p) E(2)} (no cancellation). The pass ends early if a
     * remainder bound is negligible.
     *
     * <p>The cancellation of the pairs is avoided: the remaining cancellation is between
     * {@code C} and {@code Z}.
     *
     * <p>Truncated form: with {@code m = ceil(|a|)} negative terms and
     * {@code m <= jointTruncateM}, only the pairs {@code k < m} are summed (no tail) and
     * {@code Z = zeta(s, u+m)} holds the positive terms without a partner:
     * {@code zeta(s, a) = sum_{k<m} g(k) + zeta(s, u+m)}. The pairs {@code k >= m} have the
     * sign of {@code C} and the opposite sign to {@code Z}: moving them reduces both parts
     * (no larger cancellation). A remainder exit at {@code k} is valid for either form.
     *
     * @param s Argument s (odd integer).
     * @param a Argument a (not an integer or a half-integer).
     * @param kTail Position K of the tail.
     * @return zeta(s, a)
     */
    static double zetaNegativeJointDD(int s, double a, int kTail) {
        return zetaNegativeJointDD(s, a, kTail, null, 0);
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)} when {@code a} is
     * negative and {@code s} is odd using a joint pass in double-double precision.
     *
     * @param s Argument s (odd integer).
     * @param a Argument a (not an integer or a half-integer).
     * @param kTail Position K of the tail.
     * @param z Z = zeta(s, 1-a), or zeta(s, u+m) for the truncated form, as a double-double
     * fraction (computed if null).
     * <p>Comparison with production ({@link HurwitzZeta}): production uses the series form
     * for every pair (no difference of two powers, including in the tail): the method is
     * only used close to a root, where {@code |s L(k)|} is small. It omits the remainder
     * exit (the tail at {@code K} is equally accurate); uses the scale of {@code v^-s} (the
     * scale of {@code u^-s} is the same or adjacent); and omits the scaling of the combined
     * result ({@code e0 <= 1000}: a larger scale uses the negligible rest exit of the
     * double precision joint pass). Results are identical on the test data.
     *
     * @param ez Exponent of Z.
     * @return zeta(s, a)
     * @see #zetaNegativeJointDD(int, double, int)
     */
    static double zetaNegativeJointDD(int s, double a, int kTail, DD z, int ez) {
        negativeJointDDK = -1;
        negativeJointDDTail = 0;
        negativeJointDDForced = false;
        negativeJointDDRemainder = false;
        final double x = a - Math.ceil(a);
        final double v = -x;
        final DD d = DD.ofSum(1, 2 * x);
        final double dh = d.hi();
        final long[] exp = {0};
        // Scale 2^-e0 for all terms: the larger of v^-s and u^-s
        final DD fv0 = DD.of(v).pow(-s, exp);
        final long ev0 = exp[0];
        final DD fu0 = DD.ofSum(1, x).pow(-s, exp);
        final long eu0 = exp[0];
        final long e0 = Math.max(ev0, eu0);
        // Shared atanh coefficients D_j = d^(2j+1) / (2j+1) (lazy)
        final java.util.List<DD> dj = new java.util.ArrayList<>();
        dj.add(d);
        final DD d2 = d.square();

        DD c = DD.ZERO;
        final double dist = Math.min(1 + x, v);
        final double logW = Math.log(Math.abs(dh));
        // Truncated form: pairs k < m, then Z = zeta(s, u+m)
        final double nm = 1 - Math.ceil(a);
        final boolean truncated = nm <= jointTruncateM;
        final int kMax = truncated ? (int) nm - 1 : Integer.MAX_VALUE;
        for (int k = 0;; k++) {
            if (k > 0) {
                // Remainder bound (see zetaNegativeJoint), relative to |C| (no cancellation in C)
                final double m = dist + k;
                final double logRem = -s * Math.log(m) + Math.min(logW + Math.log1p(s / m),
                                                             LN2 + Math.log1p(m / (s - 1)));
                final double logC = Math.log(Math.abs(c.hi())) + e0 * LN2;
                if (logRem < logC + Math.log(JOINT_DD_EPS)) {
                    negativeJointDDRemainder = true;
                    negativeJointDDK = k;
                    break;
                }
            }
            // y = v + k (exact); (v+k)^-s scaled
            final DD y = DD.ofSum(v, k);
            final DD fy;
            final long ey;
            if (k == 0) {
                fy = fv0;
                ey = ev0;
            } else {
                fy = y.pow(-s, exp);
                ey = exp[0];
            }
            final DD yp = fy.scalb((int) Math.max(ey - e0, -2000));
            // L(k) by the shared series if |s L(k)| is small (double estimate)
            final double slEst = 2 * s * atanh(dh / (2.0 * k + 1));
            final boolean series = Math.abs(slEst) <= JOINT_Z0;
            final DD l = series ? jointLog(dj, d2, k) : null;
            // E(-L) shared by the pair and the tail
            final DD e1 = series ? expm1Neg(l) : null;
            final DD g;
            final DD fu;
            if (series) {
                g = yp.multiply(expm1Mul(e1, s));
                fu = null;
            } else {
                // Two powers: u + k = (1 + k) + x (exact)
                final DD fuk;
                final long euk;
                if (k == 0) {
                    fuk = fu0;
                    euk = eu0;
                } else {
                    fuk = DD.ofSum(1.0 + k, x).pow(-s, exp);
                    euk = exp[0];
                }
                fu = fuk.scalb((int) Math.max(euk - e0, -2000));
                g = fu.subtract(yp);
            }
            if (truncated) {
                c = c.add(g);
                if (k == kMax) {
                    negativeJointDDK = k;
                    break;
                }
                continue;
            }
            if (k < kTail) {
                c = c.add(g);
                continue;
            }
            // Euler-Maclaurin tail at K = k
            negativeJointDDK = k;
            final double thr = Math.abs(c.add(g).hi()) * JOINT_DD_EPS;
            final DD iy = DD.ONE.divide(y);
            final DD iy2 = iy.square();
            final DD t = DD.ofSum(1.0 + k, x);
            final DD it = DD.ONE.divide(t);
            final DD it2 = it.square();
            // (u+K)^-s scaled (only needed for the difference form)
            DD tp = fu;
            // I = D(s-1) / (s-1)
            final DD ypm1 = yp.multiply(y);
            DD dsm1;
            final boolean seriesI = series;
            if (seriesI) {
                dsm1 = ypm1.multiply(expm1Mul(e1, s - 1));
            } else {
                if (tp == null) {
                    final DD fuk = t.pow(-s, exp);
                    tp = fuk.scalb((int) Math.max(exp[0] - e0, -2000));
                }
                dsm1 = tp.multiply(t).subtract(ypm1);
            }
            DD tail = dsm1.divide(s - 1).add(g.multiply(0.5));
            // Terms j >= 1: p = s + 2j - 1
            final DD e2 = series ? expm1Mul(e1, 2) : null;
            DD ep = seriesI ? expm1Mul(e1, s - 1) : null;
            DD ypj = yp.multiply(iy);
            DD tpj = tp == null ? null : tp.multiply(it);
            DD q = DD.of(s);
            double prev = Double.POSITIVE_INFINITY;
            boolean converged = false;
            for (int j = 1; j < FDD.length; j++) {
                final int p = s + 2 * j - 1;
                final DD dp;
                if (ep != null && Math.abs(l.hi()) * p <= JOINT_Z0) {
                    // E(p) = E(p-2) + E(2) + E(p-2) E(2)
                    ep = ep.add(e2).add(ep.multiply(e2));
                    dp = ypj.multiply(ep);
                } else {
                    ep = null;
                    if (tpj == null) {
                        final DD fuk = t.pow(-p, exp);
                        tpj = fuk.scalb((int) Math.max(exp[0] - e0, -2000));
                    }
                    dp = tpj.subtract(ypj);
                }
                final DD term = dp.multiply(q).multiply(FDD[j - 1]);
                final double at = Math.abs(term.hi());
                if (at <= thr) {
                    converged = true;
                    break;
                }
                if (at >= prev) {
                    break;
                }
                prev = at;
                tail = tail.add(term);
                negativeJointDDTail = j;
                ypj = ypj.multiply(iy2);
                if (tpj != null) {
                    tpj = tpj.multiply(it2);
                }
                q = q.multiply((double) p * (p + 1));
            }
            negativeJointDDForced = !converged;
            c = c.add(tail);
            break;
        }
        // Z = zeta(s, 1-a), or zeta(s, u+m) with u+m = (1+m)+x (exact as a double-double)
        final DD zd;
        final int ezd;
        if (z == null) {
            final int[] e = {0};
            final DD za = truncated ? DD.ofSum(1 + nm, x) : DD.ofDifference(1, a);
            zd = zeta(s, za, null, e, Context.DD_DOUBLE_DOUBLE);
            ezd = e[0];
        } else {
            zd = z;
            ezd = ez;
        }
        // Combine at 2^k (no overflow of the scaled C)
        final int sc = (int) Math.max(0, e0 - SCALED_D_MAX);
        final DD r = c.scalb((int) (e0 - sc)).add(zd.scalb(ezd - sc));
        return sc == 0 ? r.hi() : Math.scalb(r.hi(), sc);
    }

    /** Reciprocal factorials 1/n! in double-double precision, n in [0, 20]. */
    private static final DD[] INV_FACTORIAL;

    static {
        INV_FACTORIAL = new DD[21];
        double f = 1;
        for (int n = 0; n < INV_FACTORIAL.length; n++) {
            if (n > 0) {
                f *= n;
            }
            // n! is exact for n <= 18; for larger n the 1/n! terms are below 2^-60
            INV_FACTORIAL[n] = DD.ONE.divide(f);
        }
    }

    /** Argument limit for the expm1 series in {@link #expm1Neg(DD)}. */
    private static final double EXPM1_SERIES_LIMIT = 0x1.0p-12;

    /**
     * Compute {@code exp(-x) - 1} in double-double precision for small {@code |x|}.
     *
     * <p>The argument is halved to {@code |z| <= 2^-12}; the Taylor series uses the reciprocal
     * factorials (no division); the result is doubled using {@code E(2z) = E(z) (2 + E(z))}
     * (no cancellation).
     *
     * @param x Argument.
     * @return expm1(-x)
     */
    private static DD expm1Neg(DD x) {
        DD z = x.negate();
        int r = 0;
        if (Math.abs(z.hi()) > EXPM1_SERIES_LIMIT) {
            r = Math.getExponent(z.hi()) - Math.getExponent(EXPM1_SERIES_LIMIT) + 1;
            z = z.scalb(-r);
        }
        DD sum = z;
        DD zp = z;
        for (int n = 2; n < INV_FACTORIAL.length; n++) {
            zp = zp.multiply(z);
            final DD t = zp.multiply(INV_FACTORIAL[n]);
            sum = sum.add(t);
            if (Math.abs(t.hi()) <= JOINT_DD_EPS * Math.abs(sum.hi())) {
                break;
            }
        }
        for (int i = 0; i < r; i++) {
            sum = sum.multiply(sum.add(2));
        }
        return sum;
    }

    /**
     * Compute {@code E(n) = exp(n y) - 1} given {@code E(1) = exp(y) - 1} by binary powering
     * using {@code E(a + b) = E(a) + E(b) + E(a) E(b)}.
     *
     * @param e1 E(1).
     * @param n Multiple (n > 0).
     * @return E(n)
     */
    private static DD expm1Mul(DD e1, int n) {
        DD result = null;
        DD base = e1;
        int m = n;
        for (;;) {
            if ((m & 1) != 0) {
                result = result == null ? base : result.add(base).add(result.multiply(base));
            }
            m >>>= 1;
            if (m == 0) {
                return result;
            }
            base = base.multiply(base.add(2));
        }
    }

    /**
     * Compute atanh(x) in double precision.
     *
     * @param x Argument (|x| < 1).
     * @return atanh(x)
     */
    private static double atanh(double x) {
        return 0.5 * Math.log1p(2 * x / (1 - x));
    }

    /**
     * Compute {@code L(k) = 2 atanh(d / (2k+1))} using the shared coefficients
     * {@code D_j = d^(2j+1) / (2j+1)}, extended as required.
     *
     * @param dj Coefficients D_j (extended in place).
     * @param d2 d^2.
     * @param k Index k.
     * @return L(k)
     */
    private static DD jointLog(java.util.List<DD> dj, DD d2, int k) {
        final DD q = DD.ONE.divide(2.0 * k + 1);
        final DD q2 = q.square();
        DD qp = q;
        DD sum = dj.get(0).multiply(q);
        for (int j = 1;; j++) {
            if (j == dj.size()) {
                // d^(2j+1) / (2j+1) from the previous: D_(j-1) (2j-1) d^2 / (2j+1)
                dj.add(dj.get(j - 1).multiply(2 * j - 1).multiply(d2).divide(2 * j + 1));
            }
            qp = qp.multiply(q2);
            negativeJointDDMaxD = Math.max(negativeJointDDMaxD, dj.size());
            negativeJointDDMinD = Math.min(negativeJointDDMinD, Math.abs(dj.get(j).hi()));
            final DD t = dj.get(j).multiply(qp);
            sum = sum.add(t);
            if (Math.abs(t.hi()) <= JOINT_DD_EPS * Math.abs(sum.hi())) {
                return sum.scalb(1);
            }
        }
    }

    /**
     * Compute {@code log(1 + x)} in double-double precision for {@code |x| <= 0.25} using
     * {@code 2 atanh(x / (2 + x))}.
     *
     * @param x Argument.
     * @return log1p(x)
     */
    private static DD log1pSmall(DD x) {
        final DD w = x.divide(x.add(2));
        final DD w2 = w.square();
        DD sum = w;
        DD t = w;
        for (int j = 3;; j += 2) {
            t = t.multiply(w2);
            final DD c = t.divide(j);
            sum = sum.add(c);
            if (Math.abs(c.hi()) <= 0x1.0p-110 * Math.abs(sum.hi())) {
                return sum.scalb(1);
            }
        }
    }

    /**
     * Compute {@code exp(x) - 1} in double-double precision for {@code |x| <= 0.5} using the
     * Taylor series.
     *
     * @param x Argument.
     * @return expm1(x)
     */
    private static DD expm1Small(DD x) {
        DD sum = x;
        DD t = x;
        for (int n = 2;; n++) {
            t = t.multiply(x).divide(n);
            sum = sum.add(t);
            if (Math.abs(t.hi()) <= 0x1.0p-110 * Math.abs(sum.hi())) {
                return sum;
            }
        }
    }

    /**
     * Compute {@code x^n} in double-double precision.
     *
     * @param x Base.
     * @param n Exponent.
     * @return the power, or null if it is not finite
     */
    private static DD ddPow(DD x, int n) {
        final long[] exp = {0};
        final DD f = x.pow(n, exp);
        // f in [0.5, 1): finite for exp <= 1024 unless f rounds to 1 at exp = 1024
        if (exp[0] > Double.MAX_EXPONENT + 1) {
            return null;
        }
        final DD r = f.scalb((int) exp[0]);
        return Double.isFinite(r.hi()) ? r : null;
    }

    /**
     * Compare the hybrid negative zeta implementation with the double-double implementation.
     *
     * <p>Reports the error for each context, the share of rows evaluated using double
     * precision, and for odd s evaluated using only double precision the error binned by the
     * estimated cancellation factor.
     *
     * @param filename Data filename.
     */
    @ParameterizedTest
    @ValueSource(strings = {
        "hzeta_s2_4_na1_15_p0.5_p0x1p-1.csv", "hzeta_s2_4_na40_99_p0.5_p0x1p-1.csv",
        "hzeta_s2_4_na1_15_p0x1p-30.csv", "hzeta_s2_4_na1_15_p0.5_p0x1p-30.csv",
        "hzeta_s3_5_na1_15_p0.5_p0x1p-1.csv", "hzeta_s3_5_na40_99_p0.5_p0x1p-1.csv",
        "hzeta_s3_5_na1_15_p0x1p-30.csv", "hzeta_s3_5_na1_15_p0.5_p0x1p-30.csv",
        "hzeta_s3_5_na40_99_p0.5_p0x1p-30.csv",
        "hzeta_s6_50_na400_999_p0.5_p0x1p-3.csv", "hzeta_s7_51_na400_999_p0.5_p0x1p-3.csv",
        "hzeta_root_s3_21_na2b0_2b6.csv", "hzeta_root_s23_1067_na2b0_2b6.csv",
        "hzeta_root_s3_25_na2b7_2b11.csv", "hzeta_root_s3_21_na2b12_2b14.csv",
        "hzeta_root_s3_3_na2b15_2b15.csv",
    })
    @Disabled("Used to compare the hybrid negative zeta implementation")
    void testZetaNegativeHybrid(String filename) throws IOException {
        // Index 0 is the double-double baseline
        final NegativeContext[] contexts = {
            null,
            NegativeContext.DEFAULT,
            NegativeContext.DEFAULT.withMaxFactor(0),
            NegativeContext.DEFAULT.withMaxFactor(1.1),
            NegativeContext.DEFAULT.withMaxFactor(1.5),
            NegativeContext.DEFAULT.withMaxFactor(2),
            NegativeContext.DEFAULT.withMaxFactor(4),
            NegativeContext.DEFAULT.withMaxFactor(Double.POSITIVE_INFINITY),
            NegativeContext.DEFAULT.withLeading(true).withMaxFactor(Double.POSITIVE_INFINITY).withMaxRest(0.125),
            NegativeContext.DEFAULT.withLeading(true).withMaxFactor(Double.POSITIVE_INFINITY).withMaxRest(0.25),
            NegativeContext.DEFAULT.withLeading(true).withMaxFactor(Double.POSITIVE_INFINITY).withMaxRest(0.5),
            NegativeContext.DEFAULT.withLeading(true).withMaxFactor(Double.POSITIVE_INFINITY).withMaxRest(1),
            NegativeContext.DEFAULT.withLeading(true).withMaxFactor(Double.POSITIVE_INFINITY),
            NegativeContext.HYBRID,
        };
        final int nc = contexts.length;
        // Always double without and with the leading terms in double-double
        final int iAll = 7;
        final int iLead = nc - 2;
        final TestUtils.ErrorStatistics[] all = new TestUtils.ErrorStatistics[nc];
        final long[] doublePath = new long[nc];
        final String[] worst = new String[nc];
        final double[] worstE = new double[nc];
        for (int i = 0; i < nc; i++) {
            all[i] = new TestUtils.ErrorStatistics();
        }
        // Always double: error by parity and estimated cancellation factor (odd s)
        final double[] limits = {1.05, 1.1, 1.2, 1.5, 2, 4, 16, 256, 0x1.0p16, 0x1.0p32, Double.POSITIVE_INFINITY};
        final String[] binNames = {"always-double", "always-double-leading"};
        final TestUtils.ErrorStatistics[] even = new TestUtils.ErrorStatistics[2];
        final TestUtils.ErrorStatistics[] half = new TestUtils.ErrorStatistics[2];
        final TestUtils.ErrorStatistics[][] bins = new TestUtils.ErrorStatistics[2][limits.length];
        for (int j = 0; j < 2; j++) {
            even[j] = new TestUtils.ErrorStatistics();
            half[j] = new TestUtils.ErrorStatistics();
            for (int i = 0; i < limits.length; i++) {
                bins[j][i] = new TestUtils.ErrorStatistics();
            }
        }
        int n = 0;
        try (DataReader in = new DataReader(filename)) {
            while (in.next()) {
                final int s = (int) in.getDouble(0);
                final double a = in.getDouble(1);
                final BigDecimal expected = in.getBigDecimal(2);
                n++;
                for (int i = 0; i < nc; i++) {
                    final double z = i == 0 ? zetaNegativeDD(s, a) : zetaNegativeHybrid(s, a, contexts[i]);
                    final double e = TestUtils.assertEquals(expected, z, -Double.MAX_VALUE, null, () -> "");
                    all[i].add(e);
                    if (Math.abs(e) > worstE[i]) {
                        worstE[i] = Math.abs(e);
                        worst[i] = String.format("s=%d, a=%s", s, a);
                    }
                    if (i != 0 && negativePath == NEG_PATH_DOUBLE) {
                        doublePath[i]++;
                    }
                    final int j = i == iAll ? 0 : i == iLead ? 1 : -1;
                    if (j >= 0) {
                        if ((s & 1) == 0) {
                            even[j].add(e);
                        } else if (Double.isNaN(negativeFactor)) {
                            half[j].add(e);
                        } else if (negativePath == NEG_PATH_DOUBLE) {
                            int b = 0;
                            while (!(negativeFactor <= limits[b])) {
                                b++;
                            }
                            bins[j][b].add(e);
                        }
                    }
                }
            }
        }
        report("%s: n=%d%n", filename, n);
        for (int i = 0; i < nc; i++) {
            report("  %-40s max %8.4g rms %8.4g | double %5.1f%% | worst %s%n",
                i == 0 ? "DD (zetaNegativeDD)" : contexts[i], all[i].getMaxAbs(), all[i].getRMS(),
                100.0 * doublePath[i] / n, worst[i]);
        }
        for (int j = 0; j < 2; j++) {
            diag(filename, binNames[j], "even", even[j]);
            diag(filename, binNames[j], "half", half[j]);
            for (int i = 0; i < limits.length; i++) {
                diag(filename, binNames[j], "F<=" + limits[i], bins[j][i]);
            }
        }
    }

    @ParameterizedTest
    @MethodSource()
    void testSafePow(double x, double y, BigDecimal expected, double ulps) {
        final double actual = HurwitzZeta.safePow(x, y);
        TestUtils.assertEquals(expected, actual, ulps, null, () -> x + ", " + y);
    }

    static Stream<Arguments> testSafePow() {
        final Stream.Builder<Arguments> builder = Stream.builder();
        final SplittableRandom rng = new SplittableRandom(0x6a7f3c19e2d5b801L);

        // [1] safePow equals Math.pow outside the region (|x-1| < 2^-20 and |y| > 2^31).
        // The result is targeted to 2^e where e is in the finite (non-zero) range.
        for (int i = 0; i < 20; i++) {
            // |x-1| in [2^-20, 1)
            final double eps = Math.scalb(1 + rng.nextDouble(), -rng.nextInt(1, 21));
            final boolean above = rng.nextBoolean();
            final double x = above ? 1 + eps : 1 - eps;
            final int e = above ? -rng.nextInt(1, 1075) : rng.nextInt(1, 1021);
            final double y = e * Math.log(2) / Math.log(x);
            builder.add(Arguments.of(x, y, new BigDecimal(Math.pow(x, y)), 0.0));
        }
        for (int i = 0; i < 10; i++) {
            // |x-1| in [2^-53, 2^-20) and |y| <= 2^31
            final double eps = Math.scalb(1 + rng.nextDouble(), -rng.nextInt(21, 53));
            final double x = rng.nextBoolean() ? 1 + eps : 1 - eps;
            final double y = -rng.nextDouble() * 0x1.0p31;
            builder.add(Arguments.of(x, y, new BigDecimal(Math.pow(x, y)), 0.0));
        }

        // [2] Reference data (mpmath, 25 digits) for (1+eps)^y with |eps| < 2^-20.
        // For |y| > 2^31 and |1-x| < 2^-20 the fdlibm pow algorithm has errors of up to
        // ~700 ulp (JDK-8326547). The lower limit of |1-x| is ~1.65e-7 for x > 1 and 2^-24
        // for x < 1.
        // The error bound of the pow1p method is ~1.5 ulp.
        final double tol = 1.5;
        Stream.of(
            // Failures from the zeta test data (s, a) = (-y, x)
            "1.0000003227675152, -2194757834.781836, 2.225074184198986633183406e-308",
            "1.0000003057825648, -2312133893.9828777, 8.900294963086566956773313e-308",
            "1.0000001654292612, -4282171556.307094, 2.22507458660884096252401e-308",
            "1.0000001653721486, -4279459002.547016, 4.450145909582948640722375e-308",
            // x > 1: x^y ~ 2^e for e in {-100, -900, -1020, -1023, -1030, -1074}
            "1.0000000322394043, -2150000000.0, 7.888609210358299400587122e-31",
            "1.0000002901546758, -2150000000.0, 1.183052125212324789055485e-271",
            "1.0000003288419723, -2150000000.0, 8.900294832473877392941063e-308",
            "1.0000003298091547, -2150000000.0, 1.112537085373975559680715e-308",
            "1.0000003320659137, -2150000000.0, 8.691696114761528201819074e-311",
            "1.0000003462512561, -2150000000.0, 4.940657265989543985391232e-324",
            "1.0000000231049062, -3000000000.0, 7.888610829315991693591556e-31",
            "1.0000002079441759, -3000000000.0, 1.18305186650262727018166e-271",
            "1.0000002356700692, -3000000000.0, 8.9002933821479750305992e-308",
            "1.0000002363632166, -3000000000.0, 1.112536762327078002648335e-308",
            "1.0000002379805604, -3000000000.0, 8.691693207034904219578968e-311",
            "1.0000002481467214, -3000000000.0, 4.940656985628598726227791e-324",
            "1.0000000161950278, -4280000000.0, 7.888607398738291657356261e-31",
            "1.000000145755259, -4280000000.0, 1.183051666958879627888823e-271",
            "1.000000165189295, -4280000000.0, 8.900298582533360771283194e-308",
            "1.0000001656751458, -4280000000.0, 1.112537288606614118165554e-308",
            "1.000000166808798, -4280000000.0, 8.69169147099544735286331e-311",
            "1.0000001739346114, -4280000000.0, 4.940656235272423474816602e-324",
            // x < 1: x^y ~ 2^e for e in {100, 900, 1020, 1023}
            "0.9999999684933105, -2200000000.0, 1.267650462132827721792021e+30",
            "0.99999971643983, -2200000000.0, 8.452712227095812838726936e+270",
            "0.9999996786318134, -2200000000.0, 1.123558201403959183716814e+307",
            "0.999999677686613, -2200000000.0, 8.988464936202302661895132e+307",
            "0.9999999768950942, -3000000000.0, 1.267650655963665098558789e+30",
            "0.9999997920558674, -3000000000.0, 8.452713313205760052201532e+270",
            "0.9999997643299864, -3000000000.0, 1.123558192576534053651432e+307",
            "0.9999997636368394, -3000000000.0, 8.98846465853198825215162e+307",
            // x < 1 with |1-x| in (2^-24, 1.65e-7): fdlibm errors 681, 324 and 290 ulp
            "0.9999999160976608, -8269568499.528642, 2.134126217559637703438923e+301",
            "0.9999998914560638, -4838553054.0, 1.229024987080452687394148e+228",
            "0.9999999122317805, 5177259518.208834, 4.540235235532915885671728e-198",
            // Very large |y| (tiny |x-1|): x^y ~ 2^e for e in {-1020, 1020}
            "1.0000000007070102, -1000000000000.0, 8.899372349738193952191792e-308",
            "0.9999999992929899, -1000000000000.0, 1.123550565560633819108738e+307",
            "1.000000000000707, -1000000000000000.0, 9.081020363335436062073694e-308",
            "0.999999999999293, -1000000000000000.0, 1.101197839548217236787208e+307",
            "1.0000000000000007, -1e+18, 5.032224803489411482371937e-290",
            "0.9999999999999993, -1e+18, 1.9871926216551980330655e+289",
            // |y| at the threshold 2^31 (uses Math.pow) and above (uses pow1p)
            "1.0000003227718606, -2147483648.0, 9.332634413312831999551369e-302",
            "0.9999996772282437, -2147483648.0, 1.071508653437426160626654e+301",
            "1.0000003227717835, -2147484160.0, 9.332636310768226013597287e-302",
            "0.9999996772283206, -2147484160.0, 1.071508690937945323861027e+301"
        ).map(s -> s.split(", ")).forEach(v -> builder.add(Arguments.of(
            Double.parseDouble(v[0]), Double.parseDouble(v[1]), new BigDecimal(v[2]), tol)));

        // Limits: underflow to 0 and overflow to infinity.
        // An expected value above Double.MAX_VALUE is infinite as a double.
        final BigDecimal inf = new BigDecimal("1e400");
        final double eps = 0x1.0p-52;
        final double epsm = 0x1.0p-53;
        builder.add(Arguments.of(1 + eps, -1e301, BigDecimal.ZERO, 0.0));
        builder.add(Arguments.of(1 - epsm, -1e301, inf, 0.0));
        builder.add(Arguments.of(1 + eps, Double.NEGATIVE_INFINITY, BigDecimal.ZERO, 0.0));
        builder.add(Arguments.of(1 - epsm, Double.NEGATIVE_INFINITY, inf, 0.0));
        builder.add(Arguments.of(1 + 0x1.0p-21, -0x1.0p40, BigDecimal.ZERO, 0.0));
        builder.add(Arguments.of(1 - 0x1.0p-21, -0x1.0p40, inf, 0.0));
        // Limits of z = y ln(x) when p = y (x - 1) is at the limit for under/overflow.
        // Overflow: x < 1, y < 0: z = 710.0000846
        builder.add(Arguments.of(1 - 0x1.0p-22, -710 * 0x1.0p22, inf, 0.0));
        // Underflow: x < 1, y > 0 (not used by zeta where y < 0): z = -746.0000889
        builder.add(Arguments.of(1 - 0x1.0p-22, 746 * 0x1.0p22, BigDecimal.ZERO, 0.0));

        // [3] x = 1 is not reachable from zeta (a = 1 uses the Riemann zeta function).
        // Math.pow(1, y) is exact: 1 for finite y (see also testSafePowAtOne).
        for (final double y : new double[] {-1, -0x1.0p31, -0x1.0p32, -1e300, -Double.MAX_VALUE}) {
            builder.add(Arguments.of(1.0, y, BigDecimal.ONE, 0.0));
        }
        return builder.build();
    }

    @Test
    void testSafePowAtOne() {
        // Not reachable from zeta. Same result as Math.pow (NaN for infinite y).
        for (final double y : new double[] {Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY,
            Double.NaN}) {
            Assertions.assertEquals(Math.pow(1, y), HurwitzZeta.safePow(1, y), () -> "y=" + y);
        }
        // NaN y is not supported by zeta. Same result as Math.pow.
        Assertions.assertEquals(Double.NaN, HurwitzZeta.safePow(1 + 0x1.0p-30, Double.NaN));
    }

    /**
     * Test the factors required for the tail sum. These are computed from the numerator
     * and denominator of the Bernoulli numbers, and the factorial of 2k. The test asserts
     * that using 2k! / B_2k is more accurate than B_2k / 2k! when limited to double precision.
     */
    @Test
    void testFactors() {
        // Factorial of 2k. Initialise at k=0.
        BigInteger factorial = BigInteger.ONE;
        double sum1 = 0;
        double sum2 = 0;
        // Enough digits for quad-double precision.
        // Sufficient for testing the BigDecimal implementation with different precision.
        final MathContext mc = new MathContext(70);
        // Check precomputed factors required for N ~ M ~ P for P-bits of precision.
        final int maxK = 106;
        Assertions.assertTrue(BernoulliNumbers.isSupported(2 * maxK));
        for (int k = 1; k <= maxK; k++) {
            // 2k!
            factorial = factorial.multiply(BigInteger.valueOf((2L * k - 1) * (2L * k)));
            final BigFraction b2k = BernoulliNumbers.value(2 * k);

            // 2k! / B_2k
            final BigFraction factor1 = b2k.reciprocal().multiply(factorial);
            final double d1 = factor1.doubleValue();
            // Cross verify BigFraction vs BigDecimal
            BigDecimal v = factor1.bigDecimalValue(mc);
            Assertions.assertEquals(v.doubleValue(), d1);
            // Find ULP precision
            final double e1 = new BigDecimal(d1).subtract(v)
                .divide(new BigDecimal(Math.ulp(d1)), mc).doubleValue();
            sum1 += Math.abs(e1);

            Assertions.assertEquals(d1, RF[k - 1]);

            // Format to print the table:
            // "%s, // %s! / (%s / %s)%n", d1, 2 * k, num, denom

            // B_2k / 2k!
            final BigFraction factor2 = BigFraction.of(b2k.getNumerator(), factorial.multiply(b2k.getDenominator()));
            final double d2 = factor2.doubleValue();
            // Cross verify BigFraction vs BigDecimal
            v = factor2.bigDecimalValue(mc);
            Assertions.assertEquals(v.doubleValue(), d2);
            // Find ULP precision
            final double e2 = new BigDecimal(d2).subtract(v)
                .divide(new BigDecimal(Math.ulp(d2)), mc).doubleValue();
            sum2 += Math.abs(e2);

            Assertions.assertEquals(d2, F[k - 1]);
            Assertions.assertEquals(v, FBD[k - 1]);
            Assertions.assertEquals(DD.from(v), FDD[k - 1]);

            // Format to print the table:
            // "%s, // (%s / %s) / %s!%n", d2, num, denom, 2 * k

            // For any M, the cumulative error is lower using 2k! / B_2k
            // as the first 6/7 factors are exact and errors in the later factors
            // are comparable.
            Assertions.assertTrue(sum1 < sum2, "2k! / B_2k does not have lower combined error");
        }
    }

    @Test
    void testFractionalAddAssumptions() {
        // Adding double-double numbers.
        // With a fixed mantissa of 106 bits, numbers a+b cannot be added if they do not
        // overlap by 0.5 ulp. This is 2^-106 when the first term is in [1, 2) and b is smaller.
        // However a double-double has a floating mantissa of *at least* 106 bits.
        // When using normalised numbers such as a fractional representation the low part
        // exponent changes if the round-off from the high part has leading zeros. This expands
        // the effective mantissa:
        // x0 1-------
        // x1         10000000
        // x1         01-------
        // x1         001-------
        // A low part x1 with no leading zeros must have all trailing zeros
        // otherwise it will be larger than 0.5 ulp(x0).
        // So the practical working mantissa of a DD is 107+ bits in all but a single case.
        // With random low parts we expect the probability we can add the numbers
        // to reduce by 2 for each halving of the second term.
        // log2(scale)  p(add)
        // -107         1.000000
        // -108         0.500000
        // -109         0.250000
        // -110         0.125000
        // -111         0.062500
        // -112         0.031250
        // -107+b       2^-b
        // The helper add(DD, int, DD, int, ...) ignores a term smaller by more than 109 bits
        // (the 2^-109 context tolerance): the first ignored scale (-110) has p(add) = 0.125.

        // Special case of a 106-bit mantissa with a non-zero low part.
        // The low part is equal to 0.5 ulp(high part) and a number smaller
        // by a scale factor of 2^106 cannot be added
        final DD a = DD.ofSum(1.0, Math.scalb(1.0, -53));
        Assertions.assertEquals(a, a.add(DD.ONE.scalb(-106)), "Cannot add 1 to 1e-106");

        // Now test random mantissas.
        // Fixed seed for stability
        final SplittableRandom rng = new SplittableRandom(-2471564807353423733L);
        // A sign for each number: 1 - 0 or 1 - 2
        final IntSupplier sign = () -> 1 - (rng.nextInt() & 0x2);

        final int maxB = 10;
        final int n = 1 << (maxB + 4);
        for (int b = 0; b < maxB; b++) {
            int added = 0;
            for (int i = 0; i < n; i++) {
                // Create a number with all random bits.
                // The random numbers must have a leading 1 bit.
                // Create numbers +/- [1, 2) +/- (0, 1] scaled to be smaller that 0.5 ulp(1.0) = 2^-53.
                final double x0 = sign.getAsInt() * (1 + rng.nextDouble());
                final double x1 = sign.getAsInt() * Math.scalb(1 - rng.nextDouble(), -53);
                final double y0 = sign.getAsInt() * (1 + rng.nextDouble());
                final double y1 = sign.getAsInt() * Math.scalb(1 - rng.nextDouble(), -53);
                final DD x = DD.ofSum(x0, x1);
                final DD y = DD.ofSum(y0, y1);
                Assertions.assertEquals(x0, x.hi());
                Assertions.assertEquals(x1, x.lo());
                Assertions.assertEquals(y0, y.hi());
                Assertions.assertEquals(y1, y.lo());
                // Two double-double numbers in [1, 2).
                final DD s = x.add(y.scalb(-107 - b));
                if (!x.equals(s)) {
                    added++;
                }
            }
            // We could do a statistical test across all observations.
            // Here we just check the observed additions is approximately as expected.
            // This will fail if the additions are out by 2 which would occur if
            // the scaling base of 107 was incorrect.
            // p(added) = 2^-b
            final double expected = Math.scalb(1, -b);
            final double actual = (double) added / n;
            Assertions.assertEquals(expected, actual, expected * 0.25);
        }
    }

    @Test
    void testAddZero() {
        // Zero has an exponent of zero in the DD fractional representation.
        final int[] exp = {-42};
        final DD zero = DD.ZERO.frexp(exp);
        final int ezero = exp[0];
        Assertions.assertEquals(0, ezero);
        // Add any number to zero in fractional representation and it
        // should always be returned appropriately scaled
        final DD x = DD.ofSum(3.45, 5.67).frexp(exp);
        final int ex = exp[0];
        DD y;
        for (final int b : new int[] {0, 1, -13, -263784, 26378468, Integer.MIN_VALUE, Integer.MAX_VALUE}) {
            // Testing implementation (in this class)
            y = HurwitzZetaTest.add(zero, ezero, x, ex + b, exp, DD::add);
            Assertions.assertEquals(x, y, () -> Integer.toString(b));
            Assertions.assertEquals(ex + b, exp[0]);
            y = HurwitzZetaTest.add(x, ex + b, zero, ezero, exp, DD::add);
            Assertions.assertEquals(x, y, () -> Integer.toString(b));
            Assertions.assertEquals(ex + b, exp[0]);

            // Final version
            y = HurwitzZeta.add(zero, ezero, x, ex + b, exp);
            Assertions.assertEquals(x, y, () -> Integer.toString(b));
            Assertions.assertEquals(ex + b, exp[0]);
            y = HurwitzZeta.add(x, ex + b, zero, ezero, exp);
            Assertions.assertEquals(x, y, () -> Integer.toString(b));
            Assertions.assertEquals(ex + b, exp[0]);
        }

        // Zero added to zero.
        // Do not test scaled zero. DD.frexp will not return a scale for zero
        // so it will never be passed to the add utility function.
        y = HurwitzZetaTest.add(zero, ezero, zero, ezero, exp, DD::add);
        Assertions.assertEquals(zero, y);
        Assertions.assertEquals(ezero, exp[0]);
        y = HurwitzZeta.add(zero, ezero, zero, ezero, exp);
        Assertions.assertEquals(zero, y);
        Assertions.assertEquals(ezero, exp[0]);
    }

    /**
     * Test the precision of the double implementation of the zeta function.
     *
     * <p>Note convergence requires:
     * <pre>
     * M   N    eps
     * 8   10   2^-53
     * 10  8
     * 12  7
     * 15  6
     * 53  6
     * 15  8    2^-63
     * 26  7
     * 53  7
     * </pre>
     *
     * <p>Smaller M can prevent tail convergence before the last term and error
     * can increase due to a truncated tail. If N is too low for the size of the
     * tail it can diverge and error is extreme. This can be handled by
     * increasing N; or a emergency brake in the tail to stop when the terms
     * diverge. The second option will avoid extreme error. It will not provide
     * an accurate result for some part of the zeta domain.
     *
     * <p>The performance of the function is very dependent on N as it is
     * proportional to the number of power functjon calls. The ideal parameters
     * (N, M) should have low error across the entire domain, and ensure
     * convergence of the tail within M.
     *
     * @see #testTailConvergence2(double, double, boolean, int, int, int, int)
     */
    @ParameterizedTest
    @CsvSource({
        // Notes:
        // - N >= 7 has similar error. A lower N uses more M in the tail series.
        // - Using a high precision pow(n + x, y) lowers max error and rms.
        //   The power function computes (a+n)^-s using -s * round-off of (a+n).
        //   so the difference is greater when s is large and a is small
        //   (verified using test resources with s above 4).
        //   It does not impact a in [0, 1] where (a+n) is inexact as a^-s is magnitudes
        //   larger than all other terms.
        //   It could be applied when: a>1; s>2; and (a+n) is inexact. Here the round-off
        //   multiplied by s will be above 2^-53 and exp(-s * round-off) != 1.
        // - Using the power function to compute (a+n)^-(2k-1+s) in the tail makes no
        //   difference and will be expensive.
        // - Extended precision sum makes a small difference. Max error is similar and RMS drops.
        //   Terms are added in ascending magnitude which reduces cumulative error in double
        //   precision unless the largest terms have error. Can be helped using high precision pow.
        // - Extended precision tail sum makes no difference. The major error is in the other part
        //   of the computation.
        // - Using a smaller epsilon requires more terms in the tail but does not impact
        //   error unless epsilon is too high and the tail series can diverge.
        // - RMS drops with increasing N then plateaus. The plateau is at larger N when
        //   using the higher precision power **and** sum, e.g. N=8 vs N=10. Using one or
        //   the other N=8 is OK.
        // - The tail power term can be be very small and underflow. This can be mitigated by
        //   scaling up the power term, and scaling down another factor by an equivalent amount
        //   to extend the number of terms before underflow, or convergence.

        // TODO:
        // Add option to record errors and M to a file and plot them.
        // Require domain data for a in [0, 1].
        // Require a sub-normal curve at 2^1070 for reference.
        //
        // Test the domain data for all a > 2^b with the asymptotic formula.
        // Compare to the full evaluation then the threshold is OK.

        // The full domain data requires tail scaling: +256.
        // Without this option the tail cannot be computed when
        // the power terms -> 0.

//        // Extended precision power function (big improvement if used for all terms)
//        "7, 15, 15, -53, 256, false",
//        "7, 15, 15, -53, 257, false",
//        "7, 15, 15, -53, 259, false",
//        // With extended precision sum: +4
//        // Difference is not visible due to other errors.
//        "7, 15, 15, -53, 260, false",
//        "7, 15, 15, -53, 262, false",
//        "7, 15, 15, -53, 263, false",
//
//        // Sub-normal term: +512. Large drop in max error.
//        "7, 12, 15, -53, 771, false",
//        "7, 12, 26, -53, 771, false",
//        "7, 12, 53, -53, 771, false",
//        // With extended precision sum: +4
//        // The extended precision sum makes a small difference only when
//        // the major errors have been removed.
//        // RMS drops as N increases. Max error is variable.
//        "7, 12, 15, -53, 775, false",
//        "7, 12, 26, -53, 775, false",
//        "7, 12, 53, -53, 775, false",
//
//        // M convergence
//        // Negligible error change unless too high (> -53) where the
//        // tail may have remaining terms that can be added to the sum.
//        // If set much lower than 53-bits then N and M must be increased
//        // or tail divergence is observed.
//        "7, 10, 15, -50, 775, false", // Worse due to truncated tail
//        "8, 10, 15, -63, 775, false",
//        "7, 10, 26, -63, 775, false",
//
//        // Sub-normal zeta result and/or terms.
//        // Requires scaling of the tail series terms (option 256).
//        "7, 12, 15, -53, 263, true", // 7 + 256
//        // Using summation of sub-normal terms to prevent underflow.
//        "7, 12, 15, -53, 775, true", // 7 + 256 + 512
//        // Using summation of sub-normal terms to prevent underflow.
//        "7, 12, 18, -63, 775, true", // 7 + 256 + 512

        // Match the final implementation here
        "7, 12, 15, -53, 775, false",
    })
    @Disabled("TODO: re-enable with reporting off to exercise the code")
    void testPrecisionDouble(int ln, int un, int maxM, int bt, int options, boolean subNormal)
        throws IOException {
        // Default to not use variable convergence on series sum S.
        // Early convergence can be very bad and requires adjusting the tolerance.
        // The zeta domain data is very challenging.
        // Lower tolerance when using extended precision.
        final int extFlags = Context.EXT_SUM | Context.EXT_POW_TERMS | Context.EXT_POW_SERIES;
        final boolean extPrecision = (options & extFlags) == extFlags;
        final double maxTolerance = extPrecision ? 10 : 100;
        final double rmsTolerance = extPrecision ? 1 : 10;
        final double eps = Math.scalb(1.0, bt);
        for (int n = ln; n <= un; n++) {
            // Reset
            Arrays.fill(N, 0);
            Arrays.fill(M, 0);
            String resultFilename = null;
            if (doReporting()) {
                resultFilename = String.format("zeta_n%d_m%d_b%d_options%d.csv",
                    n, maxM, -bt, options);
            }

            final Context c = Context.of(n, maxM)
                .withEpsilon(eps)
                .withOptions(options);
            final DoublePrecisionTestCase test = new DoublePrecisionTestCase() {
                @Override
                public double getTolerance() {
                    return maxTolerance;
                }

                @Override
                public double getRmsTolerance() {
                    return rmsTolerance;
                }

                @Override
                public DoubleBinaryOperator getFunction() {
                    return (s, a) -> HurwitzZetaTest.zeta(s, a, c);
                }

                @Override
                public String[] getFilenames() {
                    // Use combined data from multiple resources in order to
                    // find N and M values. Sub-normal data is for testing tail scaling
                    return subNormal ? SUB_NORMAL_RESOURCES : TEST_RESOURCES;
                }

                @Override
                public String toString() {
                    return String.format("ZETA %s  2^%d  %3d",
                        zetaName(c.getN()), bt, options);
                }
            };
            assertFunction(test, true, resultFilename);
            // When not reporting cut the test short
            if (!doReporting()) {
                break;
            }
        }
    }

    /**
     * Test the precision of the BigDecimal implementation of the zeta function.
     *
     * <p>N and M from the tail convergence model ({@code testTailConvergenceModel}) on the
     * integer s domain between the 2^108 and 2^-1075 contours: see the rows. The BigDecimal
     * zeta is dynamic: N is a cap (forced exit). The forced exit count must be zero from the
     * model N upwards and the results unchanged for larger N. With {@link #testPrecisonDD}
     * this cross validates the model. Smaller M can prevent tail convergence before the last
     * term and error can increase.
     *
     * @see #testTailConvergenceModel
     */
    @ParameterizedTest
    @CsvSource({
        // ln, un, m, b (tail stop 2^b), digits, options, scale
        // Model (testTailConvergenceModel), integer s domain:
        // b=108: M=25 N=13 (n=12.64), M=30 N=12 (n=11.93), M=40 N=12 (n=11.71);
        // b=116 (BD_DOUBLE_DOUBLE): M=30 N=14 (n=13.07), M=40 N=13 (n=12.59).
        // Measured (16,836 rows): forced exits are zero from b=108 M=25 N=13, M=30 N=13
        // (model 11.93: the implementation stops up to 1 bit later, ~0.14 in n), M=40 N=12;
        // b=116 M=30 N=14, M=40 N=13. Results are unchanged for larger N. The error does not
        // depend on M (max 0.12 at 2^-105, 0.0008 at b=116): no power error, unlike the DD zeta.
        "11, 20, 30, -108, 36, 0, 105",
        "12, 20, 25, -108, 36, 0, 105",
        "11, 20, 40, -108, 36, 0, 105",
        "13, 20, 30, -116, 36, 0, 105",
        "12, 20, 40, -116, 36, 0, 105",

        // Full double-double precision (~34 digits)
        // Tail stop: the target precision with a 3-bit margin
        "13, 30, 106, -108, 34, 0, 105",
        // Use pow in the tail series (no difference)
        "13, 30, 106, -108, 34, 16, 105",
        // If the computation is limited to fewer bits it cannot achieve double-double precision.
        // This has implications for the DD version because DD arithmetic is typically
        // performed to a few eps of 2^-106.
        "13, 30, 106, -108, 33, 0, 105",
        // Not enough
        "13, 30, 106, -108, 32, 0, 105",
        // Full double precision (~17 digits)
        // Requires N=7. Larger N uses smaller M.
        "7, 15, 106, -55, 18, 0, 52",
        "7, 15, 106, -55, 17, 0, 52",
        // Not enough
        "7, 15, 106, -55, 16, 0, 52",
        // Quad double precision. Requires test resources to have more than 68 digits of precision
        "30, 40, 106, -214, 70, 0, 211",
        // Not enough
        "35, 40, 106, -214, 65, 0, 211",
    })
    @Disabled("TODO: re-enable with reporting off to exercise the code")
    void testPrecisionBigDecimal(int ln, int un, int m, int b, int digits, int options, int scale)
        throws IOException {
        for (int n = ln; n <= un; n++) {
            // Reset M
            Arrays.fill(M, 0);
            Arrays.fill(BD_EXIT_COUNT, 0);

            final Context c = Context.of(n, Math.min(m, FBD.length))
                .withMathContext(new MathContext(digits))
                .withEpsilon(Math.scalb(1.0, b))
                .withOptions(options);
            final ExtendedPrecisionTestCase test = new ExtendedPrecisionTestCase() {
                @Override
                public double getTolerance() {
                    // Do not fail individual cases
                    return 1e5;
                }

                @Override
                public double getRmsTolerance() {
                    // Within 10 bits of the target precision
                    return Math.scalb(1.0, 10);
                }

                @Override
                public int scale() {
                    return scale;
                }

                @Override
                public BiFunction<Integer, Double, BigDecimal> getFunction() {
                    return (s, a) -> HurwitzZetaTest.zeta(s, new BigDecimal(a), null, c);
                }

                @Override
                public String[] getFilenames() {
                    // Use resources to push zeta(s, a) beyond the limit where it will
                    // realistically be used
                    return EXT_INT_TEST_RESOURCES;
                }

                @Override
                public String toString() {
                    return String.format("ZETA %s  dps=%3d  %2d", zetaName(c.getN()), digits, options);
                }
            };
            assertFunction(test, 0, true);
            report("  N=%d M=%d 2^%d: exits remainder %d, tail %d, forced %d%n",
                n, m, b, BD_EXIT_COUNT[0], BD_EXIT_COUNT[1], BD_EXIT_COUNT[2]);
            // When not reporting cut the test short
            if (!doReporting()) {
                break;
            }
        }
    }

    /**
     * Test the precision of the DD implementation of the zeta function.
     *
     * <p>N and M from the tail convergence model ({@code testTailConvergenceModel}) on the
     * integer s domain between the 2^108 and 2^-1075 contours: see the rows. The DD zeta is
     * dynamic: N is a cap (forced exit). Smaller M can prevent tail convergence before the
     * last term and error can increase.
     *
     * <p>Differences between some options may only be observed when using a sub-set of
     * the {@link #EXT_INT_TEST_RESOURCES}. The current resources include data for zeta(s, a)
     * below the sub-normal range with a ~ s and much larger than 1. The current use case
     * for the negative a evaluation will use {@code 0 < a < 1} for the major terms on
     * both sides. Extended precision for positive a may be required for a polygamma
     * implementation but is not required for the zeta implementation.
     *
     * <p>These data contain cases where the result is not accurate to 104+ bits using DD
     * pow even when the first term is computed using DDMath pow. The next term in the
     * series (a+1)^-s can have multiple bits of error when s is large and this can
     * propagate up to the exact first term a^-s when a is far above 1. This can be fixed
     * by using DDMath for all terms, or optionally choosing to use DDMath when terms
     * (a+k)^-s are expected to have bit errors that overlap with a^-s. The error bits can
     * be approximated using ~ 16 * s, although this is a conservative upper bound and it
     * may be possible to use a few bits lower for the bound. E.g. (a+1)^-100 is expected to
     * have 1600 ulp error, or log2(1600) ~ 10.6 bits. If this overlaps with a^-100 by
     * (106 - 11) = 95-bits or more then compute using DDMath. Continue with DDMath
     * until (a+k)^-s has no overlap with a^-s. When using the ascending sum starting at
     * (a+N)^-s the running sum must be compared with the known term a^-s. When it approaches
     * overlap then switch to DDMath pow for remaining terms.
     *
     * @see #testTailConvergenceModel
     */
    @ParameterizedTest
    @CsvSource({
        // N and M from the tail convergence model (testTailConvergenceModel) on the integer s
        // domain (2^108 to 2^-1075): b=106: M=25 N=13 (n=12.30), M=30 N=12 (n=11.66);
        // b=109: M=25 N=13 (n=12.81), M=30 N=13 (n=12.07), M=40 N=12 (n=11.82).
        // The DD zeta is dynamic: N is a cap (forced exit). The forced exit count must be
        // zero from the model N upwards and the results unchanged for larger N.
        // Measured (16,836 rows): forced exits are zero from M=30 N=13, M=40 N=12, M=25 N=14
        // (model 12.81: the implementation stops up to 1 bit later), and 2^-106 M=30 N=12.
        // Integer s data (hzeta_is*, 103,672 rows) agrees. Max error (2^-106 relative): M=40 11
        // eps, M=30 and M=25 23 eps (forward terms using DD pow; fewer with a larger M).
        "12, 20, 30, -109, 1, 105, 0",
        "12, 20, 25, -109, 1, 105, 0",
        "12, 20, 40, -109, 1, 105, 0",
        "11, 20, 30, -106, 1, 105, 0",

        // Extended precision (ulp ~ 2^-105)
        // DD.pow
        "13, 30, 106, -106, 0, 105, 0",
        // DD.pow and DDMath pow are similar accuracy when s = 2 and a < 1.
        // When s is larger and a > 1 the DDMath pow gains a few bits in the result
        // but the max is ~105 bits
        "13, 30, 106, -106, 3, 105, 0",
        // DDMath.pow with DD.pow in the sum of the series.
        // This is worse than DDMath when a is above 1, i.e. DD.pow cannot
        // be selectively used for the *same* precision. However zeta evaluations
        // with a above 1 are only used: (1) as a term added to a much larger
        // zeta evaluation and precision does not require all the bits; (2)
        // in the total cancellation path which requires double precision
        "13, 30, 106, -106, 1, 105, 0",
        // Ignore below MIN_VALUE = 2^-1074
        // Has precision to ~100 bits.
        "15, 20, 106, -106, 1, 105, -1074",

        // Maximum precision. Accurate add and DDMath.pow.
        // Max ulp is ~1.
        // Note: Cancellation in the negative zeta implementation has not been observed
        // above 55-bits. This level of precision may only gain ~ 1 ulp around the roots.
        "15, 20, 106, -106, 195, 105, 0", // 3 vs 3 + 64 + 128

        // Use accurate add for all addition. Does not change accuracy when
        // the power term may have several bits of error.
        "15, 20, 106, -106, 193, 105, 0", // 1 vs 1 + 64 + 128

        // Use pow in the tail series (no difference)
        "13, 30, 106, -106, 19, 105, 0", // 3 vs 3 + 16

        // Higher tail convergence.
        // No difference to max error. RMS is lower. Higher M.
        // "13, 20, 106, -108, 3, 105, 0",
        // "13, 20, 106, -110, 3, 105, 0",

        // Double precision (ulp ~ 2^-52)
        // Ignore below MIN_VALUE = 2^-1074
        "7, 15, 106, -53, 0, 52, -1074",
        // Extra tail terms lower error in double precision
        "7, 15, 106, -58, 0, 52, -1074",
        // Not enough
        "7, 15, 106, -48, 0, 52, -1074",
    })
    @Disabled("TODO: re-enable with reporting off to exercise the code")
    void testPrecisonDD(int ln, int un, int m, int b, int options, int scale, int ignoreB)
        throws IOException {
        final double eps = Math.scalb(1.0, b);
        for (int n = ln; n <= un; n++) {
            // Reset M
            Arrays.fill(M, 0);

            Arrays.fill(DD_EXIT_COUNT, 0);
            Arrays.stream(DD_EXIT_K).forEach(x -> Arrays.fill(x, 0));
            final Context c = Context.of(n, m)
                .withEpsilon(eps)
                .withOptions(options);
            final ExtendedPrecisionTestCase test = new ExtendedPrecisionTestCase() {
                @Override
                public double getTolerance() {
                    // Do not fail individual cases
                    return 1e5;
                }

                @Override
                public double getRmsTolerance() {
                    // Within 10 bits of the target precision
                    return Math.scalb(1.0, 10);
                }

                @Override
                public int scale() {
                    return scale;
                }

                @Override
                public BiFunction<Integer, Double, BigDecimal> getFunction() {
                    return (s, a) -> HurwitzZetaTest.zeta(s, DD.of(a), c);
                }

                @Override
                public String[] getFilenames() {
                    // Use resources to push zeta(s, a) beyond the limit where it will
                    // realistically be used
                    return EXT_INT_TEST_RESOURCES;
                }

                @Override
                public String toString() {
                    return String.format("ZETA %s  2^%-4d  %3d", zetaName(c.getN()), b, options);
                }
            };
            assertFunction(test, ignoreB, true);
            // Tail exits forced at the cap N
            int maxK = 0;
            for (int k = 0; k < DD_EXIT_K[1].length; k++) {
                if (DD_EXIT_K[1][k] != 0) {
                    maxK = k;
                }
            }
            report("  N=%d M=%d 2^%d: exits single %d, remainder %d, tail %d, forced %d; max tail k %d%n",
                n, m, b, DD_EXIT_COUNT[0], DD_EXIT_COUNT[1], DD_EXIT_COUNT[2], DD_EXIT_COUNT[3], maxK);
            // When not reporting cut the test short
            if (!doReporting()) {
                break;
            }
        }
    }

    /**
     * Create a formated name for the test zeta method using the N and M used during evaluation.
     *
     * @param fixedN Fixed N.
     * @return the name
     */
    private static String zetaName(int fixedN) {
        // Get mean/max
        int maxN = 0;
        double meanN = 0;
        int n = 0;
        int maxM = 0;
        double meanM = 0;
        int m = 0;
        if (fixedN == 0) {
            for (int i = 0; i < N.length; i++) {
                if (N[i] != 0) {
                    n += N[i];
                    maxN = i;
                    meanN = i * N[i];
                }
            }
            if (n != 0) {
                maxN++;
                meanN = 1 + meanN / n;
            }
        }
        for (int i = 0; i < M.length; i++) {
            if (M[i] != 0) {
                m += M[i];
                maxM = i;
                meanM = i * M[i];
            }
        }
        // Summarize. Note the values are indices from 0 so add 1.
        if (m != 0) {
            maxM++;
            meanM = 1 + meanM / m;
        }
        if (fixedN != 0) {
            return String.format("%2d %2d [%5.2f]", fixedN, maxM, meanM);
        }
        return String.format("%2d %2d [%5.2f %5.2f]", maxN, maxM, meanN, meanM);
    }

    /**
     * Convert a fractional representation of a DD to BigDecimal.
     *
     * @param f the fractional representation in [0.5, 1)
     * @param exp the exponent
     * @return the BigDecimal
     */
    private static BigDecimal toBigDecimal(DD f, int exp) {
        // Convert to BigDecimal without losing precision for sub-normals.
        // r in [0.5, 1.0). Since the low part of the DD is floating
        // the effective mantissa is 106+ bits.
        // Try scaling the low part. If a normal number then scaling is allowed.
        // Ignore scaling of a zero low part.
        if (Math.scalb(Math.abs(f.lo()), exp) >= Double.MIN_NORMAL ||
            f.lo() == 0 && Math.scalb(Math.abs(f.hi()), exp) >= Double.MIN_NORMAL) {
            return f.scalb(exp).bigDecimalValue().round(MathContext.DECIMAL128);
        }
        // scale by 2^exp = 1 << exp
        final BigDecimal v = f.bigDecimalValue();
        if (exp < 0) {
            return v.divide(new BigDecimal(BigInteger.ONE.shiftLeft(-exp)), MathContext.DECIMAL128);
        }
        return v.multiply(new BigDecimal(BigInteger.ONE.shiftLeft(exp)), MathContext.DECIMAL128);
    }

    @ParameterizedTest
    @CsvSource({
        // s < 1 : not convergent so unsupported (nan)
        "0.23, 1.0, NaN",
        "-1.23, 1.0, NaN",
        "-Infinity, 1.0, NaN",
        // a >= +0: s = 1 : infinity (divergent).
        // Note: RiemannZeta.value(1) is NaN (pole of the analytic continuation).
        "1.0, 1.0, Infinity",
        "1.0, 345.6, Infinity",
        "1.0, 0.0, Infinity",
        // a >= +0: s = infinity; a < 1 : infinity
        "Infinity, 0.5, Infinity",
        "Infinity, 0.0, Infinity",
        // a >= +0: s = infinity; a = 1 : 1 (matches Riemann zeta)
        "Infinity, 1.0, 1.0",
        // a >= +0: s = infinity; a > 1 : 0
        "Infinity, 1.5, 0.0",
        // a = +0 : infinity
        "1.23, 0.0, Infinity",
        "2.0, 0.0, Infinity",
        "3.0, 0.0, Infinity",
        // a <= -0: s != integer : complex result (nan); also a complex infinity at a negative integer;
        // infinity is not an integer
        "1.23, -0.0, NaN",
        "1.23, -0.5, NaN",
        "1.23, -1.5, NaN",
        "1.23, -1.0, NaN",
        "1.23, -0x1.0p52, NaN",
        "1.23, -1e300, NaN",
        "Infinity, -0.0, NaN",
        "Infinity, -0.5, NaN",
        "Infinity, -1.0, NaN",
        "Infinity, -1e300, NaN",
        // a = -0 : the side of the pole is below zero (as Math.pow(a, -s)):
        // -infinity for odd s; infinity for even s
        "2.0, -0.0, Infinity",
        "3.0, -0.0, -Infinity",
        "9007199254740991, -0.0, -Infinity",
        "9007199254740992, -0.0, Infinity",
        "1e300, -0.0, Infinity",
        // a = -0; s = 1 : -infinity + divergent series (infinity) : nan
        "1.0, -0.0, NaN",
        // a = negative integer; s = even integer : infinity (from either side)
        "2.0, -1.0, Infinity",
        "2.0, -0x1.0p52, Infinity",
        "2.0, -1e300, Infinity",
        "9007199254740992, -1.0, Infinity",
        "1e300, -1.0, Infinity",
        // a = negative integer; s = odd integer : undefined (+/-infinity from above/below)
        "1.0, -1.0, NaN",
        "3.0, -1.0, NaN",
        "3.0, -0x1.0p52, NaN",
        "3.0, -9007199254740990, NaN",
        "3.0, -1e300, NaN",
        "9007199254740991, -1.0, NaN",
        // a < 0 not an integer; s = 1 : infinity (divergent)
        "1.0, -345.6, Infinity",
        "1.0, -0.5, Infinity",
        // a < 0; s = large integer (even) : infinity
        "1e300, -0.25, Infinity",
        // a = -infinity : nan
        "2.0, -Infinity, NaN",
        // nan arguments : nan
        "2.0, NaN, NaN",
        "NaN, 1.0, NaN",
        "NaN, NaN, NaN",
    })
    void testZetaSpecial(double s, double a, double z) {
        Assertions.assertEquals(z, HurwitzZeta.value(s, a));
    }

    /**
     * Test the special cases for {@code s = 2} match those for {@code s = 4}. The function
     * with {@code s = 2} is computed using {@link Trigamma}; {@code s = 4} is computed using
     * the zeta implementation. Both are even integers and have the same rules for the poles
     * at zero and the negative integers, and for non-finite {@code a}. A non-integer negative
     * {@code a} must be finite and positive for both.
     */
    @ParameterizedTest
    @ValueSource(doubles = {0.0, -0.0, -1, -2, -63, -0x1.0p52, -9007199254740990.0, -1e300,
        -0.5, -1.5, -1e-300, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.NaN})
    void testZetaSpecialEvenS(double a) {
        final double z2 = HurwitzZeta.value(2, a);
        final double z4 = HurwitzZeta.value(4, a);
        if (Double.isFinite(z4) && z4 != 0) {
            Assertions.assertTrue(z2 > 0 && Double.isFinite(z2),
                () -> "zeta(2, " + a + ") = " + z2 + ", zeta(4, " + a + ") = " + z4);
        } else {
            Assertions.assertEquals(z4, z2, () -> "zeta(2, " + a + ") != zeta(4, " + a + ")");
        }
    }

    @ParameterizedTest
    @MethodSource
    void testZetaExtremes(double s, double a, double z) {
        TestUtils.assertEquals(z, HurwitzZeta.value(s, a), 2);
    }

    static Stream<Arguments> testZetaExtremes() {
        final double min = Double.MIN_VALUE;
        final double minNormal = Double.MIN_NORMAL;
        final double max = Double.MAX_VALUE;
        final double below1 = Math.nextDown(1.0);
        final double above1 = Math.nextUp(1.0);
        final double inf = Double.POSITIVE_INFINITY;
        // s in [above1, max]; a in [min, minNormal, below1, 1, above1, max].
        // a = 1 is computed by RiemannZeta.
        // A result outside the double range is commented with its value to 3 significant
        // figures, or the natural logarithm if too large or small to write as a decimal.
        return Stream.of(
            // Reference values from mpmath version 1.4.1.
            // Patched to address issue #1198
            Arguments.of(above1, min, inf), // 2.02e+323
            Arguments.of(above1, minNormal, 4.494232837156496e307),
            Arguments.of(above1, below1, 4503599627370497.0),
            Arguments.of(above1, 1.0, 4503599627370497.0),
            Arguments.of(above1, above1, 4503599627370497.0),
            Arguments.of(above1, max, 4503599627369786.0),
            Arguments.of(max, min, inf), // log(z) = 1.34e+311
            Arguments.of(max, minNormal, inf), // log(z) = 1.27e+311
            Arguments.of(max, below1, inf), // log(z) = 2.00e+292
            Arguments.of(max, 1.0, 1.0),
            Arguments.of(max, above1, 0.0), // log(z) = -3.99e+292
            Arguments.of(max, max, 0.0) // log(z) = -1.28e+311
        );
    }

    /**
     * Test the function is monotonic in {@code a} at {@code a = 1}, where the evaluation
     * switches to the Riemann zeta function: zeta is decreasing in {@code a}, so
     * {@code zeta(s, below1) >= zeta(s, 1) >= zeta(s, above1)}, where {@code below1} and
     * {@code above1} are the doubles adjacent to 1.
     *
     * <p>The values of {@code s} are the extremes and the switch points of either method:
     * the threshold of {@code s} where the Riemann zeta function is 1 (~53), and the
     * single-term threshold of the Hurwitz zeta function (350).
     */
    @ParameterizedTest
    @ValueSource(doubles = {1.0000000000000002, 1.5, 2, 4, 16, 36, 52.99999999999999, 53,
        53.000000000670404, 53.00000000067041, 64, 349.99999999999994, 350, 1e10, Double.MAX_VALUE})
    void testZetaMonotonicAtA1(double s) {
        final double below1 = Math.nextDown(1.0);
        final double above1 = Math.nextUp(1.0);
        final double z0 = HurwitzZeta.value(s, below1);
        final double z1 = HurwitzZeta.value(s, 1);
        final double z2 = HurwitzZeta.value(s, above1);
        Assertions.assertTrue(z0 >= z1, () -> "zeta(s, below1) < zeta(s, 1): " + z0 + " < " + z1);
        Assertions.assertTrue(z1 >= z2, () -> "zeta(s, 1) < zeta(s, above1): " + z1 + " < " + z2);
    }

    /**
     * Test the function is monotonic in {@code s} at {@code s = 2}, where the evaluation
     * switches to the trigamma function. Uses {@code zeta(below2, a)}, {@code zeta(2, a)} and
     * {@code zeta(above2, a)}, where {@code below2} and {@code above2} are the doubles adjacent
     * to 2. The derivative in {@code s} is zero at {@code a ~ 0.6526}: zeta is increasing in
     * {@code s} below this (the term {@code a^-s} dominates) and decreasing above.
     *
     * <p>The values of {@code a} are the switch points of the trigamma evaluation (the pole
     * term below 2^-30; the shift of (0, 1) to [1, 2]; the rational functions on [1, 2],
     * (2, 4] and above 4), the Riemann zeta function at {@code a = 1}, and large {@code a}.
     * Each changes the result by about 1 ulp or more per ulp of {@code s}. Values of
     * {@code a} near 0.65, where zeta is flat in {@code s}, are not used: an ulp error in the
     * result can be larger than the change.
     */
    @ParameterizedTest
    @ValueSource(doubles = {0x1.0p-30, 1e-3, 1, 1.5, 1.9999999999999998, 2, 2.0000000000000004, 3, 4,
        4.000000000000001, 8, 0x1.0p20, 0x1.0p53, 1e300})
    void testZetaMonotonicAtS2(double a) {
        final double below2 = Math.nextDown(2.0);
        final double above2 = Math.nextUp(2.0);
        final double z0 = HurwitzZeta.value(below2, a);
        final double z1 = HurwitzZeta.value(2, a);
        final double z2 = HurwitzZeta.value(above2, a);
        if (a < 0.6525758055138013) {
            Assertions.assertTrue(z0 <= z1, () -> "zeta(below2, a) > zeta(2, a): " + z0 + " > " + z1);
            Assertions.assertTrue(z1 <= z2, () -> "zeta(2, a) > zeta(above2, a): " + z1 + " > " + z2);
        } else {
            Assertions.assertTrue(z0 >= z1, () -> "zeta(below2, a) < zeta(2, a): " + z0 + " < " + z1);
            Assertions.assertTrue(z1 >= z2, () -> "zeta(2, a) < zeta(above2, a): " + z1 + " < " + z2);
        }
    }

    /**
     * Test the hybrid negative a evaluation at the poles a = -0.0, -1, -2, ... matches
     * {@link HurwitzZeta#value(double, double)}: -0.0 selects the side of the pole (odd s:
     * -infinity); at a negative integer even s is +infinity and odd s is NaN (the limits from
     * each side differ).
     */
    @ParameterizedTest
    @ValueSource(ints = {2, 3, 4, 5, 33, 34, 1066, 1067, 1851})
    void testZetaNegativeHybridPoles(int s) {
        for (final double a : new double[] {-0.0, -1, -2, -3, -1024, -0x1.0p52, -0x1.0p53, -1e300}) {
            final double expected = HurwitzZeta.value(s, a);
            Assertions.assertEquals(expected, zetaNegativeHybrid(s, a, NegativeContext.HYBRID),
                () -> "s=" + s + ", a=" + a);
            Assertions.assertEquals((s & 1) == 1 ? (a == 0 ? Double.NEGATIVE_INFINITY : Double.NaN) :
                Double.POSITIVE_INFINITY, expected, () -> "production s=" + s + ", a=" + a);
        }
    }

    /**
     * Test the function is monotonic in {@code a} around half-integers {@code a = -(n + 1/2)}
     * for odd {@code s}. The derivative is {@code -s zeta(s+1, a)} and {@code zeta(s+1, a) > 0}
     * for even {@code s+1}, so the function is strictly decreasing on each pole interval
     * {@code (-(n+1), -n)}. At a half-integer the terms either side of zero cancel exactly and
     * {@code zeta(s, a) = zeta(s, n + 3/2)} may be evaluated using positive {@code a}; the
     * neighbouring doubles require the summation of terms of opposite sign. The values must
     * not increase over {@code h - 2 ulp, ..., h + 2 ulp} within the same pole interval.
     *
     * <p>The change of the function over one ulp of {@code a} at {@code h} is at least ~97 ulp
     * of the result (smallest at {@code s = 3, a = -1/2}; it increases with {@code s} and
     * {@code n}), far above the error of either evaluation.
     *
     * <p>The values of {@code s} cover small s (the root next to the half-integer is resolved by
     * the doubles), the switch to the half-integer being the double root (s ~ 30 at
     * {@code a = -1/2}), large s and the overflow (1067) and underflow (1851) limits.
     */
    @ParameterizedTest
    @ValueSource(ints = {3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 25, 29, 31, 33, 51, 101, 255, 383, 511,
        1023, 1065, 1067, 1851})
    void testZetaMonotonicWithOddSAtNegativeHalfIntegerA(int s) {
        final ArrayList<Double> list = new ArrayList<>();
        for (int n = 0; n <= 100; n++) {
            list.add(n + 0.5);
        }
        for (int k = 10; k <= 50; k += 10) {
            list.add(Math.scalb(1.0, k) - 0.5);
            list.add(Math.scalb(1.0, k) + 0.5);
        }
        list.add(0x1.0p51 + 0.5);
        list.add(0x1.0p52 - 0.5);
        final double[] a = new double[5];
        final double[] z = new double[5];
        for (final double v : list) {
            final double h = -v;
            a[2] = h;
            a[1] = Math.nextDown(h);
            a[0] = Math.nextDown(a[1]);
            a[3] = Math.nextUp(h);
            a[4] = Math.nextUp(a[3]);
            for (int i = 0; i < 5; i++) {
                z[i] = HurwitzZeta.value(s, a[i]);
            }
            final double ca = Math.ceil(h);
            for (int i = 1; i < 5; i++) {
                // Same open pole interval only: the function jumps from -inf to inf at a pole
                if (Math.ceil(a[i - 1]) != ca || Math.ceil(a[i]) != ca ||
                    Math.rint(a[i - 1]) == a[i - 1] || Math.rint(a[i]) == a[i]) {
                    continue;
                }
                final double a0 = a[i - 1];
                final double a1 = a[i];
                final double z0 = z[i - 1];
                final double z1 = z[i];
                Assertions.assertTrue(z0 >= z1,
                    () -> String.format("zeta(%d, %s) < zeta(%d, %s): %s < %s", s, a0, s, a1, z0, z1));
            }
        }
    }

    /**
     * Spot tests for the zeta function to check various points in the domain and extreme values.
     */
    @ParameterizedTest
    @MethodSource(value = "testZetaSpot")
    void testZetaSpot(double s, double a, double z, int ulp) {
        assertClose(HurwitzZeta::value, s, a, z, ulp);
    }

    /**
     * Spot tests for the zeta function using {@code a = 1}. Uses data from the Riemman zeta test.
     */
    @ParameterizedTest
    @MethodSource(value = "org.apache.commons.numbers.gamma.RiemannZetaTest#testZetaSpot")
    void testZeta1Spot(double s, double z, int ulp) {
        // Cannot be called with s < 1
        Assumptions.assumeTrue(s >= 1);
        assertClose(HurwitzZeta::value, s, 1.0, z, ulp);
    }

    /**
     * Spot tests for the double-precision test implementation.
     */
    @ParameterizedTest
    @MethodSource(value = "testZetaSpot")
    void testZetaDoubleSpot(double s, double a, double z, int ulp) {
        if (a > 0) {
            // The final version calls RiemmanZeta and has different ULP tolerances
            final int u = a == 1 ? ulp + 1 : ulp;
            assertClose((x, y) -> HurwitzZetaTest.zeta(x, y, Context.DOUBLE), s, a, z, u);
        }
    }

    /**
     * Spot tests for the negative zeta test implementations.
     */
    @ParameterizedTest
    @MethodSource(value = "testZetaSpot")
    void testZetaNegativeSpot(double s, double a, double z, int ulp) {
        if (a < 0 && s < Integer.MAX_VALUE) {
            assertClose((x, y) -> HurwitzZetaTest.zetaNegativeBD((int) x, y), s, a, z, ulp);
            assertClose((x, y) -> HurwitzZetaTest.zetaNegativeDD((int) x, y), s, a, z, ulp);
        }
    }

    static Stream<Arguments> testZetaSpot() {
        final double inf = Double.POSITIVE_INFINITY;
        return Stream.of(
            // Reference values from mpmath version 1.4.1.
            // from mpmath import mp, zeta
            // mp.dps = 30; mp.pretty = True
            // def f(s, a):
            //   print(f'Arguments.of({s}, {a}, {zeta(s, a)}, 0),')
            // f(1.001, 1) etc.
            Arguments.of(1.001, 0.999, 1000.57893532226893974131793946, 1),
            Arguments.of(1.001, 1, 1000.57728847601162684806668989, 0),
            Arguments.of(1.001, 1.001, 1000.57564403708096426589811664, 1),
            Arguments.of(1.001, 3, 999.077634929516400548962369402, 0),
            Arguments.of(1.001, 156.78, 994.961087152463264230812967825, 1),
            Arguments.of(1.001, 345600, 987.327939500118316838908716646, 1),
            Arguments.of(1.001, 100000000.0, 981.747943025003254769065166246, 1),
            Arguments.of(1.001, 1000000000.0, 979.48998540929872849188230117, 1),
            Arguments.of(1.001, 10000000000.0, 977.237220955969649930501114761, 0),
            Arguments.of(1.001, 8.374e+19, 955.1620677642774549247109353, 0),
            Arguments.of(1.001, 7.2834e+238, 576.949320020341985622075858479, 0),
            Arguments.of(1.1678, 1, 6.54877176355186372373480299218, 1),
            Arguments.of(1.1678, 2.5, 5.29477174574315816738362779184, 1),
            Arguments.of(1.1678, 5.765, 4.50848224904053531500311915417, 1),
            Arguments.of(1.1678, 87698, 0.882622082916184877125466190512, 1),
            Arguments.of(1.1678, 1098765, 0.577489707637839655591145476126, 1),
            Arguments.of(1.1678, 100000000.0, 0.27089940045667952429754209707, 0),
            Arguments.of(1.1678, 1000000000.0, 0.184080609461973448176589687532, 1),
            Arguments.of(1.1678, 10000000000.0, 0.125085809513774573322512635067, 1),
            Arguments.of(1.1678, 6.786e+70, 7.75645430994177324455600419939e-12, 0),
            Arguments.of(1.3567, 1, 3.40603490577277492861753138946, 1),
            Arguments.of(1.3567, 12, 1.17295098623816176759602458034, 1),
            Arguments.of(1.3567, 267, 0.382340735582659556038655214163, 0),
            Arguments.of(1.3567, 100000000.0, 0.00392732544562110257556960028487, 1),
            Arguments.of(1.3567, 1000000000.0, 0.0017274158124759523689829065186, 0),
            Arguments.of(1.3567, 6780000000.0, 0.000872764873809386121835245990354, 1),
            Arguments.of(1.3567, 10000000000.0, 0.000759795803739606906900648768122, 1),
            Arguments.of(1.3567, 2.394279e+25, 2.48282011395930739748191376465e-09, 0),
            Arguments.of(1.3567, 1.37e+201, 5.03765781298315620677652110278e-72, 0),
            Arguments.of(1.9183, 1.234, 1.31039727875809754102393633608, 0),
            Arguments.of(1.9183, 2.234, 0.642314727500847848717986207886, 1),
            Arguments.of(1.9183, 32, 0.0458231265360237920443268300232, 1),
            Arguments.of(1.9183, 189, 0.00886331331419119681212176796288, 0),
            Arguments.of(1.9183, 26378, 9.48410976427270589834458588242e-05, 1),
            Arguments.of(1.9183, 1484793, 2.34193449523082289840265727697e-06, 1),
            Arguments.of(1.9183, 100000000.0, 4.90473353191884545392736492566e-08, 1),
            Arguments.of(1.9183, 1000000000.0, 5.91991424826323516752379877396e-09, 1),
            Arguments.of(1.9183, 10000000000.0, 7.14521688264220831940065076935e-10, 1),
            Arguments.of(1.9183, 7.18923e+79, 5.06551945929778382002806813887e-74, 1),
            Arguments.of(1.9183, 2.3423e+159, 4.87385597076733868223619309795e-147, 0),
            Arguments.of(1.9183, 3.4535e+303, 1.98532564832533048061338098412e-279, 1),

            // Large s
            Arguments.of(1001, 1, 1.0, 0),
            Arguments.of(1001, 1.3, 8.76403979411431591130552997055e-115, 0),
            Arguments.of(1001, 2, 4.66631809251609439495044772362e-302, 0),
            Arguments.of(1001, 3, 0, 0),

            Arguments.of(26783400000000.0, 1.0000000000000002, 0.994070539579705196633883729806, 0),
            // a^-s computed using HurwitzZeta.safePow (-0.73 ulp)
            Arguments.of(26783400000000.0, 1.0000000000002, 0.00470868956401873280652247209542, 1),
            Arguments.of(26783400000000.0, 1.0000000002, 0, 0),

            Arguments.of(1e+18, 1, 1.0, 0),
            Arguments.of(1e+18, 1.0000000000000002, 3.69192903582901397705695784205e-97, 0),
            Arguments.of(1e+18, 1.0000000000000004, 1.36303400055980247979692825583e-193, 1),

            Arguments.of(1e+19, 1, 1.0, 0),
            Arguments.of(1e+19, 1.0000000000000002, 0, 0),

            // Large s with large a
            Arguments.of(50, 20, 9.7412887436036448537718048483189669464194616553866e-66, 1),
            // XXX: mpmath disagrees with matlab
            Arguments.of(50, 200, 4.0877905547003724197061862269315573442276635335729e-115, 26000),
            // On this case using mp.dps=50,80,100 has differences in the first 12 digits
            Arguments.of(50, 2000, 3.6698119961414421907531687439376998787130928517259e-164, 600000),
            Arguments.of(50, 20000, 3.6296607820625266676514381487393861416851065066219e-213, 265),
            // --- matlab agrees with our implementation
            // 1 ULP on x86_64 (Math.pow intrinsic)
            Arguments.of(50, 200, 4.0877905546774699327612047878897e-115, 1),
            Arguments.of(50, 2000, 3.6698119957034991027055454908981e-164, 0),
            Arguments.of(50, 20000, 3.6296607820623517558146318095834e-213, 0),
            // --- end matlab
            Arguments.of(50, 200000, 3.6256621473059150264825344395019993470971219502611e-262, 1),
            Arguments.of(50, 2000000, 3.625262448698370064130045968154440065060042043605e-311, 2),
            Arguments.of(50, 3000000, 8.5283690506160333026898323949253691719144047850959e-320, 3),
            Arguments.of(50, 3500000, 4.4717013098147129077153665995697691837355569545233e-323, 0),
            Arguments.of(50, 4000000, 0, 0), // 6.43e-326
            Arguments.of(5, 10000000000.0, 2.5000000005000000000416666666666666666666666666529e-41, 1),
            Arguments.of(5, 100000000000.0, 2.5000000000500000000004166666666666666666666666667e-45, 0),
            Arguments.of(5, 1000000000000.0, 2.5000000000050000000000041666666666666666666666667e-49, 1),
            Arguments.of(5, 10000000000000.0, 2.5000000000005000000000000416666666666666666666667e-53, 1),
            Arguments.of(5, 100000000000000.0, 2.5000000000000500000000000004166666666666666666667e-57, 1),
            Arguments.of(5, 1000000000000000.0, 2.5000000000000050000000000000041666666666666666667e-61, 1),

            // a^-s underflows
            // a = 2^-53 - 100 : Below asymptotic threshold
            Arguments.of(21, 9007199254740892.0, 4.04738577073239488356976513074e-321, 0),
            Arguments.of(21.1, 9007199254740892.0, 1.02223221121124030233647572377e-322, 0),
            Arguments.of(21.15, 9007199254740892.0, 1.62457991690996194160345547236e-323, 0),
            // Zeta ~ Double.MIN_VALUE
            Arguments.of(108, 1000, 9.85479262642312000966259642922e-324, 0),
            Arguments.of(107, 1060, 2.0597259802867861753987491314e-323, 0),

            // Requires M=12 when N=9.
            // This is largest M noted during development when the RMS error is close to optimal.
            Arguments.of(31.76, 8.23, 8.6811830191090714059294777379e-30, 1),
            Arguments.of(31.76, 11.23, 4.68180272588528321856530594913e-34, 0),
            Arguments.of(31.76, 12.23, 3.17258072050987981477830566397e-35, 0),
            Arguments.of(31.76, 13.23, 2.66312289027731475813712555339e-36, 1),
            Arguments.of(31.76, 14.23, 2.68377485329827353841985109724e-37, 2),
            Arguments.of(31.76, 15.23, 3.1669792006042583105605159352e-38, 1),
            Arguments.of(31.76, 17.23, 6.55526711653597399706064463689e-40, 0),
            Arguments.of(31.76, 19.23, 2.08909657211945256234757218604e-41, 1),

            Arguments.of(61.76, 30.23, 4.27875492887441652081612955782e-92, 2),

            // s -> large, a == 1
            // Asymptote of Riemann zeta function: 1 + 2^-s
            Arguments.of(25.67, 1, 1.00000001873152459253171691257, 0),
            Arguments.of(29.67, 1, 1.00000000117069191296622655835, 0),
            Arguments.of(39.67, 1, 1.00000000000114324712238181431, 0),
            Arguments.of(59.67, 1, 1.00000000000000000109028530523, 0),
            Arguments.of(69.67, 1, 1.00000000000000000000106473174, 0),
            Arguments.of(89.67, 1, 1.00000000000000000000000000102, 0),

            // a in [0, 1]
            Arguments.of(1.5, 0.5, 4.77653794755483324857662766936, 1),
            Arguments.of(1.5, 0.1, 34.0529755150756003469433380579, 1),
            Arguments.of(1.5, 0.9, 2.83731486390441065293824846471, 0),
            Arguments.of(1.234, 0.9, 5.06661932437970945786497350413, 1),
            Arguments.of(1.234, 0.567, 6.18461364443178731103712531596, 1),
            Arguments.of(1.234, 0.1567, 14.4639283884787232559726455653, 0),

            // a < 0 (non-integer) and s is a positive integer
            Arguments.of(2, -0.1567, 42.8461979972498360068058012169, 1),
            Arguments.of(3, -0.1567, -257.977656635792432293119990256, 0),
            Arguments.of(4, -0.1567, 1660.62037088089365709488623999, 0),
            Arguments.of(2, -5.1567, 44.004434644084193441570355425, 1),
            Arguments.of(3, -5.1567, -258.776505481263060632140556707, 0),
            Arguments.of(4, -5.1567, 1661.24004757051316284917148769, 1),

            Arguments.of(2, -1.00000000001567, 4072555449182211754851.99822909, 0),
            Arguments.of(3, -1.00000000001567, -2.59896546788095560752643092304e+32, 0),
            Arguments.of(2, -1.0000000000000002, 2.0282409603651670423947251286e+31, 0),

            // a close to half integer
            Arguments.of(2, -11.499, 9.7864096532064037170689523814012513283574378908625, 0),
            Arguments.of(2, -21.499, 9.8242530207688014634659878248899978896965690833573, 1),

            // -0.5 < a < 0 ; 1 + a may be inexact ; s is large : a -> -0.5
            Arguments.of(26, -0.49999999999999994, 134217728.00002640146373806618122596018906243147027, 0),
            // This has very large cancellation of terms either side of 0.
            // Computed with Math.pow(x, -s) + Math.pow(1+x, -s) the relative error is 0.023.
            Arguments.of(27, -0.49999999999999994, 1.6796301108582691430718404414343395058370129217631e-05, 5),

            // a is odd has cancellation.
            // ULP tolerance is very dependent on the JDK pow implementation.
            Arguments.of(3, -21.499, -0.09637775418460447271221850760411324846873791133448, 1),
            Arguments.of(3, -21.501, 0.098442803974649377073746600966748291488497220978961, 1),
            Arguments.of(5, -21.499, -0.64094298652061283507484770384318604647832428321319, 1),
            Arguments.of(5, -21.501, 0.64094511727200934057870930923285174211166495014722, 1),
            Arguments.of(3, -7.5000000001, 0.007782265638668063994730919817396152634504258389332, 1),
            Arguments.of(3, -7.4999999999, 0.0077822461572358593294768713462220939956242365981849, 1),
            Arguments.of(3, -7.499999999999999, 0.0077822558978654467309133842121074379966549149936996, 2),
            Arguments.of(3, -7.500000000000001, 0.0077822558980384765932871763254914638339941060968054, 3),

            // s is odd and a is half-integer -> total cancellation
            Arguments.of(3, -12.5, 0.0029542182928941203954486528445780501312428003881805, 1),
            Arguments.of(5, -23.5, 7.5243259573223049042413305168073933156343070954263e-07, 1),
            // s is even and a is half-integer -> no cancellation (sum below 0 is mirrored above 0)
            Arguments.of(2, -12.5, 9.792719176487780248390899866936566735096179245964, 0),
            Arguments.of(4, -23.5, 32.469672919579233053403733014746340086149182248433, 0),

            // Overflow the sum of the series with a < 0
            Arguments.of(18, -1.0000000000000002, 5.8086597987413400890549316334e+281, 0),
            Arguments.of(19, -1.0000000000000002, -2.61598781051334795153424084243e+297, 0),
            Arguments.of(20, -1.0000000000000002, inf, 0), // 1.18e313
            Arguments.of(21, -1.0000000000000002, -inf, 0), // -5.31e328
            // The leading term d^-s (d = distance of a to the nearest integer) is in
            // [2^1024 (1 - 2^-54), 2^1024): below 2^1024 but rounds to infinity in double
            // (and double-double) precision. Found by enumerating d for all s in [2, 1067].
            // The result is just above MAX_VALUE + ulp/2: correctly rounded to infinity;
            // MAX_VALUE is within 1 ulp. The rows with s = 632 share d: the overflowing
            // term is either side of the pole (x = a - ceil(a) near -1/3 or -2/3), with
            // |a| < 1 and |a| > 1.
            Arguments.of(29, -2.347075443708112e-11, -inf, 1), // -1.80e+308 (MAX_VALUE + 0.61 ulp)
            Arguments.of(632, -0.32527837890483924, inf, 1), // 1.80e+308 (MAX_VALUE + 0.507 ulp)
            Arguments.of(632, -0.6747216210951608, inf, 1),
            Arguments.of(632, -1.3252783789048392, inf, 1),
            Arguments.of(632, -1.6747216210951608, inf, 1),
            // Odd s with a leading term above 2^1025: the overflow test requires the two
            // largest terms to differ by a factor of 2 (no cancellation) and the larger term
            // to be at least 2^1026. Cases where either condition fails are evaluated.
            Arguments.of(1025, -151.50003270464506, 4.824642223354747393282708e+307, 0), // neither
            Arguments.of(1029, -4.491327384999435E8, -inf, 0), // -1.34e309 (the larger term)
            Arguments.of(53, -0.999998500161264, inf, 0), // 4.67e308 (the factor 2)
            Arguments.of(1027, -9.499798992821908, -inf, 0), // -1.22e309 (both)
            // Odd s: lower bound on the result from the leading pair is not positive
            Arguments.of(27, -2.499999999999999, -0.00001287460326944011581999699, 0),
            // Odd s close to a root: the cancellation (bits) requires the double-double
            // joint pass. Untruncated form with the Euler-Maclaurin tail (|a| > 12), and
            // the truncated form (|a| <= 12).
            Arguments.of(3, -980.4999999946687, 2.340185713190286304410332e-10, 0), // 35.1
            Arguments.of(3, -0.49571567691303836, -3.191996148755971899233683e-15, 0), // 51.2
            Arguments.of(7, -1.4999994893184783, -2.837794447308109020219544e-11, 0), // 42.0
            Arguments.of(3, -7.4999201058178455, -9.575489020162251176135456e-9, 0), // 29.7

            // Overflow the sum of the series with a > 0
            Arguments.of(18, 2e-16, 3.81469726562500143524108492804e+282, 0),
            Arguments.of(19, 2e-16, 1.90734863281250075748835037869e+298, 0),
            Arguments.of(20, 2e-16, inf, 0), // 9.54e313

            Arguments.of(18, -0.9999999999999998, 5.8086597987413400890549316334e+281, 0),
            Arguments.of(19, -0.9999999999999998, 2.61598781051334795153424084243e+297, 0),
            Arguments.of(20, -0.9999999999999998, inf, 0), // 1.178e313
            Arguments.of(21, -0.9999999999999998, inf, 0), // 5.31e328
            // s > 1024 0.5^-s overflows with odd or even s
            Arguments.of(1025, -1.25, -inf, 0), // -1.29e617
            Arguments.of(1024, -1.75, inf, 0), // 3.23e616
            // s > 1065 (0.5+/-u)^-s with u=2^-54 overflows with odd or even s
            Arguments.of(1095, -1.25, -inf, 0), // -4.61e+661
            Arguments.of(1098, -1.75, inf, 0), // 1.15e+661

            // Eventually [0.5 +/- ulp(a)]^-s - [0.5 -/+ ulp(a)]^-s will overflow.
            // Even s is limited by 0.5^-1024, or 2^-1023
            Arguments.of(1020, -0.49999999999999994, 2.24711641857789488466163150291e+307, 0),
            Arguments.of(1022, -0.49999999999999994, 8.98846567431157953864652601186e+307, 0),
            Arguments.of(1024, -0.49999999999999994, inf, 0), // 3.56e+308
            Arguments.of(1020, -0.5000000000000001, 2.24711641857789488466163154618e+307, 0),
            Arguments.of(1022, -0.5000000000000001, 8.98846567431157953864652618561e+307, 0),
            Arguments.of(1024, -0.5000000000000001, inf, 0), // 3.56e+308
            // For code coverage
            Arguments.of(1068, -0.49999999999999994, inf, 0), // 6.32e+321
            Arguments.of(1068, -0.5000000000000001, inf, 0), // 6.32e+321
            // Odd s has cancellation and s > 1024
            Arguments.of(1061, -0.49999999999999994, -5.82077763699010369293454836251e+306, 0),
            Arguments.of(1063, -0.49999999999999994, -2.332699954051076428120424094e+307, 0),
            Arguments.of(1065, -0.49999999999999994, -9.34835541322444551626811537202e+307, 0),
            Arguments.of(1067, -0.49999999999999994, -inf, 0), // -3.75e+308
            Arguments.of(1061, -0.5000000000000001, 1.1641555273980207385869096725e+307, 0),
            Arguments.of(1063, -0.5000000000000001, 4.66539990810215285624084818801e+307, 0),
            Arguments.of(1065, -0.5000000000000001, inf, 0), // 1.87e+308
            Arguments.of(1067, -0.5000000000000001, inf, 0), // 7.49e+308
            // very large s: will be odd if cast to a long which will incorrectly trigger the
            // cancellation path with s half-integer; s should be detected as even.
            Arguments.of(1e+19, -1.25, inf, 0), // 1.88e+6020599913279623904
            Arguments.of(1e+19, -1.5, inf, 0), // 2.74e+3010299956639811952
            Arguments.of(1e+19, -1.75, inf, 0), // 1.88e+6020599913279623904

            // When a is < -1 and the number of terms is small a summation is used.
            // Hit the edge case where the first term has an exponent much smaller than 0.
            // Adding the fractional representation to zero should be the first term
            Arguments.of(182, -1.5000000000000002, 1.22599643269271108668667762575e+55, 0),

            // Large a and/or s have (a+n)^-s as sub-normal
            // 1 ULP on x86_64 (Math.pow intrinsic)
            Arguments.of(143, 124.5, 3.61590594362399955089661789179e-300, 1),

            // Large a and/or s have a^-s as sub-normal
            Arguments.of(147, 124.5, 1.48298686245279271827660650487e-308, 2),
            Arguments.of(148, 124.5, 1.18689831491506998542539609447e-310, 4),
            Arguments.of(149, 124.5, 9.499650589522059112318304392e-313, 1),
            Arguments.of(152, 124.5, 4.87185978234820120308892496184e-319, 1),

            // Note: large negative a can be evaluated as complex using mpmath.
            // To obtain a real result requires the digits of precision (dps)
            // to be set above |a|. Larger a are tested using Matlab.
            // mp.dps = 70
            Arguments.of(2, -66.26738, 17.78437226907544744370996767080669047664124490204306137519070727420819, 0),
            Arguments.of(3, -66.26738, -50.12250472489562851240391661869509127911964240532672215389564430564016, 0),

            // s is odd and a is half-integer -> total cancellation
            // Test with large s: zeta(s, a) = zeta(s, 1 - a)
            // Note: mpmath or MATLAB do not recognise this case and compute
            // with the configured decimal precision. This can suffer cancellation
            // so cases are checked using f(s, 1 - a).
            // Cross verified using https://www.wolframalpha.com/input?i=HurwitzZeta
            Arguments.of(1199, -0.5, 7.35496130541141006844938414845e-212, 0),
            Arguments.of(1599, -0.5, 2.69201062691590466247243270165e-282, 1),
            Arguments.of(1799, -0.5, 1.62863948177150213207306826673e-317, 0),
            Arguments.of(1821, -0.5, 2.17679363860391259822822464064e-321, 0),
            Arguments.of(1831, -0.5, 3.77489320044438771289217773716e-323, 0),
            Arguments.of(1835, -0.5, 7.45657916137163005015738812279e-324, 0),
            Arguments.of(1837, -0.5, 3.31403518283183557784772805457e-324, 0),
            Arguments.of(1839, -0.5, 0, 0), // 1.47e-324
            Arguments.of(1841, -0.5, 0, 0), // 6.55e-325
            Arguments.of(25, -1.5, 1.12615058406163209167415852865e-10, 1),
            Arguments.of(13, -11.5, 8.94160424473182258196042781849e-15, 1),

            // Large s computed using zeta(s, 1 - a)
            // a = -1.5 : zeta(s, 2.5).
            // Verified using WolframAlpha HurwitzZeta without the identity (1 - a)
            // https://www.wolframalpha.com/input?i=HurwitzZeta%28327%2C-1.5%29
            Arguments.of(327, -1.5, 7.47510270791220464622169555878e-131, 0),
            Arguments.of(679, -1.5, 6.29120897946407243273186899998e-271, 1),
            Arguments.of(779, -1.5, 1.01095830534845946704119374011e-310, 0),
            Arguments.of(791, -1.5, 1.69610658558250597457949882757e-315, 0),
            Arguments.of(801, -1.5, 1.77849665908376178480067256262e-319, 0),
            Arguments.of(805, -1.5, 4.55295144725443016908972176031e-321, 0),
            Arguments.of(1099, -1.5, 0, 0), // 4.61e-438
            // a = -123.5 : zeta(s, 124.5)
            // *** Note some error here from mpmath ***
            // *** Mismatch bits: ceil(log2(ulp)) ***
            // *** Repeated below using WolframAlpha ***
            Arguments.of(33, -123.5, 3.19237825509754559298777006642e-69, 3400000), // 22-bits
            Arguments.of(133, -123.5, 3.36756171921967259297351128082e-279, 0),
            Arguments.of(143, -123.5, 3.61590594362399955089661789179e-300, 1750), // 11-bits
            Arguments.of(153, -123.5, 3.89993978254564232599612355239e-321, 0),
            Arguments.of(155, -123.5, 0, 0), // 2.50e-325

            // Computed using https://www.wolframalpha.com/input?i=HurwitzZeta
            Arguments.of(33, -123.5, 3.192378253351764442262703039055841594302566e-69, 0),
            // Note: WolframAlpha is the same using HurwitzZeta(143, 124.5)
            // This case requires using a scaled power in the tail (whole summation)
            // due to (a+n)^-(1+s) being sub-normal.
            Arguments.of(143, -123.5, 3.615905943623999550732130915723115628045590e-300, 0),

            // Copied from a = 124.5 cases
            Arguments.of(147, -123.5, 1.48298686245279271827660650487e-308, 0),
            Arguments.of(149, -123.5, 9.499650589522059112318304392e-313, 0),

            // -------

            // Reference values using Matlab R2026a Symbolic Math Toolbox
            //   vpa(hurwitzZeta(sym(s, 'f'), sym(a, 'f')))
            // Note: The use of 'f' uses the floating-point conversion as N * 2^e
            // where N is the mantissa and e is the exponent.

            // large negative a
            Arguments.of(2, -126.26738, 17.791460939023473438160367544592, 0),
            Arguments.of(3, -126.26738, -50.122585766014119719214807501752, 0),
            Arguments.of(2, -12326.26738, 17.79926823859865890222951879278, 1),
            Arguments.of(3, -12326.26738, -50.122616876585709689690102522698, 0),
            Arguments.of(2, -12326.06738, 223.58067369905866158686397531508, 0),
            Arguments.of(3, -12326.06738, -3268.4963860622797455849029641482, 0),

            // very large negative a (not feasible using a sum of the negative terms)
            Arguments.of(2, -12326165757157.066, 230.08687018030868985783440062902, 0),
            Arguments.of(3, -12326165757157.066, -3414.424543876135548542972795997, 0),

            // Worst case of extreme cancellation. When a -> half-integer
            // and the low series is the full range possible given 0.5+/-2^-b
            Arguments.of(3, -0.5 + 0x1p-54, 0.41439832211715462961751618626938, 0),
            Arguments.of(3, -0.5 + 0x1p-53, 0.41439832211714926143686524195861, 0),
            Arguments.of(3, -0.5 - 0x1p-53, 0.41439832211717073415946901920171, 0),
            Arguments.of(3, -1.5 + 0x1p-52, 0.11810202582084209719727895331851, 0),
            Arguments.of(3, -1.5 - 0x1p-52, 0.11810202582088530580646271524921, 0),
            Arguments.of(3, -3.5 + 0x1p-51, 0.0307784106604705956811455131349, 0),
            Arguments.of(3, -3.5 - 0x1p-51, 0.030778410660557098867785659805987, 0),
            Arguments.of(3, -7.5 + 0x1p-50, 0.0077822558978654467309133842121074, 0),
            Arguments.of(3, -7.5 - 0x1p-50, 0.0077822558980384765932871763254915, 0),
            Arguments.of(3, -15.5 + 0x1p-49, 0.0019512219787038490075394821332913, 0),
            Arguments.of(3, -15.5 - 0x1p-49, 0.0019512219790499147520220765569762, 0),
            Arguments.of(3, -31.5 + 0x1p-48, 0.00048816210820002952659777173497611, 0),
            Arguments.of(3, -31.5 - 0x1p-48, 0.00048816210889216253017517339304625, 0),
            Arguments.of(3, -63.5 + 0x1p-47, 0.00012206286228806035641514115942213, 0),
            Arguments.of(3, -63.5 - 0x1p-47, 0.00012206286367232674283574332594035, 0),
            Arguments.of(3, -127.5 + 0x1p-46, 0.000030517111096024468697569156501944, 0),
            Arguments.of(3, -127.5 - 0x1p-46, 0.000030517113864557336393645086698446, 0),
            Arguments.of(3, -255.5 + 0x1p-45, 0.0000076293626591457113750252501943586, 0),
            Arguments.of(3, -255.5 - 0x1p-45, 0.0000076293681962114704832983463164781, 0),
            Arguments.of(3, -511.5 + 0x1p-44, 0.0000019073412767613820522958206941628, 0),
            Arguments.of(3, -511.5 - 0x1p-44, 0.0000019073523508929061980225612021874, 0),
            Arguments.of(3, -1023.5 + 0x1p-43, 0.00000047682597038482563656491683673066, 0),
            Arguments.of(3, -1023.5 - 0x1p-43, 0.00000047684811864787541032292535846052, 0),
            Arguments.of(3, -2047.5 + 0x1p-42, 0.00000011918713418230492155747450649894, 0),
            Arguments.of(3, -2047.5 - 0x1p-42, 0.00000011923143070840483965021033635372, 0),
            Arguments.of(3, -4095.5 + 0x1p-41, 0.000000029758025417506153675797113283396, 0),
            Arguments.of(3, -4095.5 - 0x1p-41, 0.000000029846618469706082505485151864752, 0),
            // Limit of a double-double summation of opposing terms from 0.5 +/- 2^-40
            Arguments.of(3, -8191.5 + 0x1p-40, 0.0000000073619875169683123404158617742165, 0),
            Arguments.of(3, -8191.5 - 0x1p-40, 0.0000000075391736213681931608483274726682, 0),
            Arguments.of(3, -16383.5 + 0x1p-39, 0.0000000016854590430963498434783046783686, 0),
            Arguments.of(3, -16383.5 - 0x1p-39, 0.0000000020398312518961172746074881289298, 0),
            // 50 ulp = Loss of ~ 6-bits of precision
            Arguments.of(3, -65535.5 + 0x1p-37, -0.00000000059232909577937793989464549320949, 0),
            Arguments.of(3, -65535.5 - 0x1p-37, 0.00000000082515973941969504164666837084463, 0),
            Arguments.of(3, -1048575.5 + 0x1p-33, -0.000000011339455934241697907112956454121, 0),
            Arguments.of(3, -1048575.5 - 0x1p-33, 0.000000011340365428943470628555741917531, 0),

            // Check some larger powers
            Arguments.of(7, -31.5 + 0x1p-48, 0.00000000014222080058151244961535769914742, 0),
            Arguments.of(9, -127.5 - 0x1p-46, 0.00000000026193893956547650755982737479515, 0),
            Arguments.of(5, -1023.5 - 0x1p-43, 0.00000000007309223831961703808738193264568, 0),

            Arguments.of(1.5, 4789, 0.0289021565574206125831622859402, 1),
            Arguments.of(2.345, 12.789, 0.0254390524135780630410689989495, 1),
            Arguments.of(1.345, 12.789, 1.2196695365743183226009917322, 1),
            Arguments.of(1.345, 1278.9, 0.245686258677206272154248922088, 1),
            Arguments.of(4.345, 28697.9, 0.000000000000000366539298049937530342298075842, 1),
            Arguments.of(1.345, 1278562927.9, 0.00209103729002248575358360674936, 0),
            // large s before underflow
            Arguments.of(23.45, 12.789, 0.0000000000000000000000000134520611728481431909082787144, 0),
            Arguments.of(23.45, 1278.9, 8.01879331040682555147782226582e-72, 1),
            Arguments.of(23.45, 1278562927.9, 1.59541010013538002585127908428e-206, 1),
            Arguments.of(234.5, 12.789, 2.7978232305220904641253847499e-260, 0),
            Arguments.of(234.5, 17.89, 1.83179298527375942363255194085e-294, 0),
            // small s -> 1
            Arguments.of(1.00001, 1.789, 99999.7231466483928005870213366, 1),
            Arguments.of(1.00001, 17.89, 99997.1440070978817356297446315, 1),
            Arguments.of(1.00001, 1278562927.89, 99979.0331951153772621341875866, 1),
            Arguments.of(1.0000000000000002, 1.789, 4503599627370495.72314713725233, 1),
            Arguments.of(1.0000000000000002, 1278562927.89, 4503599627370475.03099742881301, 0),

            // Spurious failures fixed during development
            Arguments.of(1121.1037200772555, 9.007199254740992E15, 0, 0),
            Arguments.of(1121.1037200772555, Math.nextUp(1.0), 0.999999999999751064967395493924, 0),
            Arguments.of(1501.7021967661672, 1.535965979848382, 1.28927911063640602864022163763e-280, 0),
            Arguments.of(798.4098080701187, 2.44681658669993, 5.45529373005882626521193147626e-311, 1),
            Arguments.of(1.0046876033700256, 2.774626370847173E13, 184.515447750242937071464589999, 1),
            Arguments.of(20.23754877788927, 9.134550490612894E15, 4.69193621258128469920282580169e-309, 1),
            Arguments.of(180.26951483738634, 48.74884443673853, 5.28237171057885999029501238706e-305, 1),
            Arguments.of(1.0427289765022538, 3.94996781319737E-16, 11523336262829300.1663588738791, 0),
            Arguments.of(27316.932399926933, 1.000594477194544, 8.90143446783861878886084556464e-8, 0),
            // Math.pow error for a close to 1 (JDK-8326547)
            Arguments.of(2.1974639503776107E9, 1.0000003226854666, 1.11253695389048414136973600602e-308, 1),
            // Single term a^-s using pow1p: overflow when y ln(a) > 710 but y (a - 1) = 710
            Arguments.of(2977955840.0, 1 - 0x1.0p-22, inf, 0), // exp(710.0000846)
            Arguments.of(Math.nextUp(1.0), 9.007199254740992E15, 4503599627370459.26319943032305, 0),
            // Overflow in the asymptotic route for a > 2^1022 and s close to 1
            Arguments.of(1.002044817372783, 2.4556476451709237E307, 115.024067724309762755075135287, 0),
            // Double-double product underflow in the asymptotic route for results below 2^-968
            Arguments.of(2.1096221839493223, 9.091266420109529e+276, 4.31907967478574634904584890711e-308, 1),
            Arguments.of(2.542275862431792, 1.4853749225771663e+199, 4.30449952640673410172013808583e-308, 1)
        );
    }

    @ParameterizedTest
    @EnumSource(value = ZetaTestCase.class)
    void testZeta(ZetaTestCase tc) {
        // Cases starting with T_ are for testing code.
        // This can be configured to skip most cases to reduce runtime.
        assertFunction(tc, tc.name().startsWith("T_"), null);
    }

    @ParameterizedTest
    @EnumSource(value = ExtZetaTestCase.class)
    void testZeta(ExtZetaTestCase tc) {
        // Cases starting with T_ are for testing code.
        // This can be configured to skip most cases to reduce runtime.
        assertFunction(tc, 0, tc.name().startsWith("T_"));
    }

    /**
     * Assert the function is close to the expected value.
     *
     * @param fun Function
     * @param x Input value
     * @param y Input value
     * @param expected Expected value
     * @param tolerance the tolerance
     */
    private static void assertClose(DoubleBinaryOperator fun, double x, double y, double expected, int tolerance) {
        final double actual = fun.applyAsDouble(x, y);
        TestUtils.assertEquals(expected, actual, tolerance, null, () -> x + ", " + y);
    }

    /**
     * Assert the function using extended precision.
     *
     * @param tc Test case
     * @param allowSkips Allow skipping cases when not reporting
     * @param resultFilename The name of a result file to record the error
     */
    private static void assertFunction(DoublePrecisionTestCase tc, boolean allowSkips,
        String resultFilename) {
        final TestUtils.ErrorStatistics stats = new TestUtils.ErrorStatistics();
        final boolean noSkips = !allowSkips || doReporting() || resultFilename != null;
        final BooleanSupplier skip = createSkipSupplier(noSkips, 7);
        // Allow optional save of result to file
        try (PrintStream out = resultFilename == null ? null : getPrintStream(resultFilename)) {
            final StringBuilder sb = new StringBuilder(512);
            if (out != null) {
                out.println("s,a,z,ulp_error,m");
            }
            long time = System.nanoTime();
            for (final String filename : tc.getFilenames()) {
                try (DataReader in = new DataReader(filename)) {
                    while (in.next()) {
                        if (skip.getAsBoolean()) {
                            continue;
                        }
                        try {
                            final double s = in.getDouble(0);
                            final double a = in.getDouble(1);
                            final double actual = tc.getFunction().applyAsDouble(s, a);
                            final BigDecimal expected = in.getBigDecimal(2);
                            double e = TestUtils.assertEquals(expected, actual, tc.getTolerance(), stats::add,
                                () -> tc + " s=" + s + ", a=" + a);
                            if (out != null) {
                                // No special formatting required.
                                // Print the raw fields and the error.
                                final String[] fields = in.getFields();
                                sb.setLength(0);
                                for (int i = 0; i < 3; i++) {
                                    sb.append(fields[i]).append(',');
                                }
                                sb.append(e).append(',').append(lastM);
                                out.println(sb.toString());
                            }
                        } catch (final NumberFormatException ex) {
                            Assertions.fail("Failed to load data: " + Arrays.toString(in.getFields()), ex);
                        }
                    }
                } catch (final IOException ex) {
                    Assertions.fail("Failed to load data: " + filename, ex);
                }
            }
            time = System.nanoTime() - time;
            assertRms(tc, stats, time);
        } catch (IOException e) {
            Assertions.fail("Failed to write to result file: " + resultFilename, e);
        }
    }

    /**
     * Assert the function using extended precision.
     *
     * <p>Can ignore results below {@code 2^ignoreB} when {@code ignoreB < 0}.
     * Use to ignore extremely sub-normal results that cannot affect the zeta result
     * in double precision.
     *
     * @param tc Test case
     * @param ignoreB Base-2 exponent of results to ignore
     * @param allowSkips Allow skipping cases when not reporting
     */
    private static void assertFunction(ExtendedPrecisionTestCase tc, int ignoreB, boolean allowSkips) {
        final TestUtils.ErrorStatistics stats = new TestUtils.ErrorStatistics();
        BigDecimal ignore = BigDecimal.ZERO;
        if (ignoreB < 0) {
            ignore = BigDecimal.ONE.divide(new BigDecimal(BigInteger.ONE.shiftLeft(-ignoreB)), MathContext.DECIMAL64);
        }
        final boolean noSkips = !allowSkips || doReporting();
        final BooleanSupplier skip = createSkipSupplier(noSkips, 7);
        final long start = System.nanoTime();
        for (final String filename : tc.getFilenames()) {
            try (DataReader in = new DataReader(filename)) {
                while (in.next()) {
                    if (skip.getAsBoolean()) {
                        continue;
                    }
                    try {
                        final double x = in.getDouble(0);
                        final int s = (int) x;
                        Assertions.assertEquals(x, s, "Expecting integer s");
                        final double y = in.getDouble(1);
                        final BigDecimal expected = in.getBigDecimal(2);
                        if (ignoreB < 0 && expected.compareTo(ignore) <= 0) {
                            continue;
                        }
                        final BigDecimal actual = tc.getFunction().apply(s, y);
                        TestUtils.assertEquals(expected, actual, tc.getTolerance(), tc.scale(),
                            stats::add,
                            () -> tc + " x=" + x + ", y=" + y);
                    } catch (final NumberFormatException ex) {
                        Assertions.fail("Failed to load data: " + Arrays.toString(in.getFields()), ex);
                    }
                }
            } catch (final IOException ex) {
                Assertions.fail("Failed to load data: " + filename, ex);
            }
        }
        assertRms(tc, stats, System.nanoTime() - start);
    }

    /**
     * Assert the Root Mean Square (RMS) error of the function is below the allowed
     * maximum for the specified TestError.
     *
     * @param te Test error
     * @param stats Error statistics
     * @param nanos Duration in nanoseconds
     */
    private static void assertRms(TestError te, TestUtils.ErrorStatistics stats, long nanos) {
        final double rms = stats.getRMS();
        debugRms(te.toString(), stats.getMaxAbs(), rms, stats.getMean(), stats.size(), nanos);
        Assertions.assertTrue(rms <= te.getRmsTolerance(),
            () -> String.format("%s RMS %s < %s", te, rms, te.getRmsTolerance()));
    }

    /**
     * Output the maximum and RMS ulp for the named test. Used for reporting the
     * errors and setting appropriate test tolerances. This is relevant across
     * different JDK implementations where the java.util.Math functions used in
     * BoostGamma may compute to different accuracy.
     *
     * @param name Test name
     * @param maxAbsUlp Maximum |ulp|
     * @param rmsUlp RMS ulp
     * @param meanUlp Mean ulp
     * @param size Number of measurements
     * @param nanos Duration in nanoseconds
     */
    private static void debugRms(String name, double maxAbsUlp, double rmsUlp, double meanUlp,
        int size, long nanos) {
        if (doReporting()) {
            report("%-38s   max %14.6g   RMS %14.6g   mean %14.6g  n %5d  (%.3gms)%n",
                name, maxAbsUlp, rmsUlp, meanUlp, size, nanos * 1e-6);
        }
    }

    /**
     * Check if reporting to stdout. Prints the JDK version on first return of true.
     *
     * <p>Some test fixtures also use the reporting setting to configure random
     * skipping of tests to reduce build times.
     *
     * @return true if reporting
     * @see #reporting
     */
    private static boolean doReporting() {
        if (reporting < 0) {
            return false;
        }
        if (reporting == 0) {
            reporting = 1;
            report("JDK %s %s%n",
                System.getProperty("java.vm.vendor"),
                System.getProperty("java.vm.version")
            );
        }
        return true;
    }

    /**
     * Print the formatted message to stdout.
     *
     * <p><strong>WARNING: Use only in testing code</strong>.
     * No message will be printed when the reporting flag is not configured.
     *
     * @param format Format string.
     * @param args Arguments.
     * @see java.io.PrintStream#printf(String, Object...)
     */
    private static void report(String format, Object... args) {
        if (reporting >= 0) {
            // CHECKSTYLE: stop regexp
            System.out.printf(format, args);
            // CHECKSTYLE: stop regexp
        }
    }

    @Test
    void testSkipSupplier() {
        for (int b = 0; b < 5; b++) {
            // No skips when reporting
            final BooleanSupplier skip = createSkipSupplier(true, b);
            final int interval = 1 << b;
            int count = 0;
            final int total = 10 * interval;
            for (int i = total; i-- >= 0;) {
                if (skip.getAsBoolean()) {
                    count++;
                }
            }
            Assertions.assertEquals(0, count);
        }
        for (int b = 0; b < 5; b++) {
            // Skips
            final BooleanSupplier skip = createSkipSupplier(false, b);
            final int interval = 1 << b;
            int count = 0;
            final int total = 10 * interval;
            for (int i = total; i-- >= 0;) {
                if (skip.getAsBoolean()) {
                    count++;
                }
            }
            // p(not skip) = 1/interval
            final double expected = Math.scalb(1, -b);
            // observed (not skip)
            final double actual = (total - count) / (double) total;
            final int c = count;
            // This may not be exact as the skips are pseudo-random
            Assertions.assertEquals(expected, actual, expected * 0.1,
                () -> String.format("%d : %d/%d", interval, c, total));
        }
    }

    /**
     * Create a supplier that will return {@code false} at regular intervals
     * to signal that a processing a series should not skip the item.
     *
     * <p>If {@code noSkips} is {@code true} this always returns {@code false}.
     *
     * <p>If {@code noSkips} is {@code false} this returns {@code false} at intervals
     * of {@code 2^b}.
     *
     * <p>This allows the class to exercise a subset of test cases for tests
     * that target testing code. The testing code will be run but the time cost
     * is reduced to maintain reasonable build times.
     *
     * @param noSkips the no skips flag
     * @param b the exponent of the interval
     * @return the supplier
     */
    private static BooleanSupplier createSkipSupplier(boolean noSkips, int b) {
        if (noSkips) {
            // Do not skip
            return () -> false;
        }
        // A test that is not reporting. Run at intervals of 2^b
        final int[] counter = {ThreadLocalRandom.current().nextInt()};
        final int mask = (1 << b) - 1;
        return () -> (++counter[0] & mask) != 0;
    }

    /**
     * Get the scaled tail terms used in the zeta evaluation.
     * The terms are scaled to be 2^106 larger.
     *
     * @param m the maximum number of terms
     * @param apn the value of (a+n)
     * @param s the value of s
     * @return the tail terms
     */
    private static double[] getScaledTailTerms(int m, double apn, double s) {
        // (s)_{2k-1} * (a+n)^-(2k-1+s) * B_2k / 2k!
        final double[] t = new double[m];
        final double apn2 = apn * apn;
        double f = 0x1p-916 * s;
        double p = 0x1p1022 * Math.pow(apn, -(1 + s));
        if (p < Double.MIN_NORMAL) {
            p = Math.pow(apn, -(1 + s) * 0.5);
            p = p * 0x1p1022 * p;
            if (p == 0) {
                return t;
            }
        }
        double k2 = 1;
        for (int i = 0; i < m; i++) {
            t[i] = f * p * F[i];
            // If f overflows and p underflow this will create inf*0 = NaN
            if (Double.isNaN(t[i])) {
                t[i] = 0;
                break;
            }
            // Update (a+n)^-(2k-1+s)
            p /= apn2;
            // f = s * (s+1) * (s+2) * ... * (s+2k-2)
            f *= s + k2;
            k2 += 1.0;
            f *= s + k2;
            k2 += 1.0;
        }
        return t;
    }

    /**
     * Get the tail terms used in the zeta evaluation.
     * Uses a DD fractional representation to prevent underflow.
     *
     * @param m the maximum number of terms
     * @param apn the value of (a+n)
     * @param s the value of s
     * @param et exponent of t (output)
     * @return the tail terms
     */
    private static DD[] getTailTerms(int m, DD apn, int s, int[] et) {
        // (s)_{2k-1} * (a+n)^-(2k-1+s) * B_2k / 2k!
        final DD[] t = new DD[m];
        final long[] e = {0};
        final int[] exp = {0};
        // Rising factorial term : (s)_{2k-1}
        DD f = DD.of(s).frexp(exp);
        long ef = exp[0];
        // Initialise (a+n)^-(2k-1+s) to (a+n)^-(1+s)
        DD p = DDMath.pow(apn, -(1 + s), e);
        long ep = e[0];
        // Divide by (a+n)^2 using multiplication
        final DD apn2 = DDMath.pow(apn, -2, e);
        long eapn = e[0];
        for (int k = 0; k < m; k++) {
            // FDD is finite. f*p in [0.25, 2).
            t[k] = f.multiply(p).multiply(FDD[k]).frexp(exp);
            et[k] = intExponent(ef + ep + exp[0]);
            // p = (a+n)^-(2k-1+s)
            p = p.multiply(apn2).frexp(exp);
            ep += exp[0] + eapn;
            // f = s * (s+1) * (s+2) * ... * (s+2k-2)
            // compute the multiplicand as a long as it cannot overflow when M is small
            // This is cast to double is is fine when s < 2^26.
            f = f.multiply((s + (2L * k) + 1) * (s + (2L * k) + 2)).frexp(exp);
            ef += exp[0];
        }
        return t;
    }

    // TODO - Remove this
//    /**
//     * For a given (s, a), test if convergence is possible in the tail series T within M
//     * terms to double precision using the configured N for the series sum S.
//     *
//     * <p>This uses real {@code s > 1.0}. Note that the tail series eventually diverges as
//     * the Pochammer term (s)_2k-1 (eventually) grows faster than the power and Bernoulli
//     * factor terms reduce. If the tail does not converge within a set M then the result
//     * is error limited by the omitted residual term R.
//     *
//     * <p>As N increases the magnitude of the tail terms reduce compared to the sum S + I.
//     * At the limit when N is infinite then this is simply the infinite zeta series and no
//     * other terms are used. In practice choosing too small an N can give very inaccurate
//     * results if the tail diverges significantly.
//     *
//     * <p>The terms S using N and T using M evaluate the same number of power terms. So N
//     * ~ M is reasonable. However the tail power term can be computed using iterative
//     * updates and is faster. A performant implementation can use {@code N < M}.
//     *
//     * <p>This test computes the point (a+n) where an update to find the magnitude of the
//     * M-th term of the tail series is 1. Any (a+n) after this threshold will have a
//     * converging tail series in the first M terms. Any (a+n) below this will diverge. The
//     * choice of N then requires that terms in the tail series are below the epsilon of
//     * zeta(s, a) before it diverges. Use of the tail can then be stopped before
//     * it diverges.
//     *
//     * <p>This test will assert that the tail for (a+N) is not used before it diverges.
//     * It does not provide errors for an implementation using N and M and the optimal
//     * choice for N may be higher. It does provide the minimum N that should be used
//     * when testing errors of different implementations for a given table size M. Any lower
//     * N can have very high error.
//     *
//     * <p>Note: The test M is used to find where the M-th and (M-1)-th terms are the same.
//     * If a test passes at M=9, all sampled points converged within (M-1) tail terms. So
//     * the test M is 1 higher than the required table size of pre-computed tail factors
//     * for an implementation to avoid tail divergence. If the table size is larger
//     * the implementation may use extra table values for higher (a+n) which can impact
//     * precision.
//     *
//     * <p>Note as s increases the series is strongly convergent for small a, and will
//     * underflow a double for large a. As (a+n) increases the magnitude of the tail
//     * terms reduces compared to the other terms S+I. Thus choosing N requires a value
//     * large enough to avoid excess use of the tail when a is close to 0, and moderate
//     * use when a is small to medium.
//     *
//     * <p>This test is slow when enumerating all supported s. Tests that should pass are
//     * configured to skip samples from a when not in reporting mode. Skipping is periodic
//     * with a random start. When run many times this should visit all points since the
//     * samples are deterministic. Tests that fail as N is too low run without skipping.
//     */
//    @ParameterizedTest
//    @CsvSource({
//        // double precision
//        // Deterministic failure; then enumerate and random sampling when expected to pass.
//        // Use of a smaller tail M requires higher N (this test finds the smallest N
//        // to avoid using diverging tail terms within size M; if the tail is smaller
//        // then N must be higher). Accuracy of the function before/beyond the
//        // point (a+n) where the tail converges within M is not tested.
//
//        // Enumerate and random sampling when expected to pass.
//        // Timings when no reporting is configured are < 1s per test.
//
//        // Note: N ~ M ~ P for P-bits of precision
//        // M=53 requires N >= 6 to converge
//        "1.0000000000000002, 1075, false, -250, 53, 53, -5",
//        "1.0000000000000002, 1075, false, -250, 53, 53, 6",
//        "1.0000000000000002, 1075, false, 250, 53, 53, 6",
//
//        // Smaller M will truncate the tail before it diverges.
//        // May require higher N to converge within the M-th term.
//        "1.0000000000000002, 1075, false, -250, 26, 53, -5",
//        "1.0000000000000002, 1075, false, -250, 26, 53, 6",
//        "1.0000000000000002, 1075, false, 250, 26, 53, 6",
//
//        "1.0000000000000002, 1075, false, -250, 13, 53, -6",
//        "1.0000000000000002, 1075, false, -250, 13, 53, 7",
//        "1.0000000000000002, 1075, false, 250, 13, 53, 7",
//
//        // double-double precision
//        // Note the tail may underflow in this implementation where the DD
//        // implementation would not. The limit is the same as the issue
//        // occurs for s -> 1 and small a.
//        // M=106 requires N >= 18 to converge
//        "1.0000000000000002, 1075, false, -250, 106, 106, -11",
//        "1.0000000000000002, 1075, false, -250, 106, 106, 12",
//        "1.0000000000000002, 1075, false, 250, 106, 106, 12",
//
//        // Smaller M
//        "1.0000000000000002, 1075, false, -250, 53, 106, -11",
//        "1.0000000000000002, 1075, false, -250, 53, 106, 12",
//        "1.0000000000000002, 1075, false, 250, 53, 106, 12",
//        "1.0000000000000002, 1075, false, -250, 26, 106, -12",
//        "1.0000000000000002, 1075, false, -250, 26, 106, 13",
//        "1.0000000000000002, 1075, false, 250, 26, 106, 13",
//    })
//    void testTailConvergence(double minS, double maxS, boolean uniform, int samples, int m,
//            int b, int testN) {
//        // Negative N for tests that should fail
//        final boolean expectedToFail = testN < 0;
//        final boolean noSkips = doReporting() || expectedToFail;
//        final int expectedN = Math.abs(testN);
//
//        Assertions.assertTrue(minS > 1);
//        Assertions.assertTrue(maxS > minS);
//        Assertions.assertTrue(m > 0);
//        Assertions.assertNotEquals(0, samples);
//        Assertions.assertTrue(b > 40);
//        Assertions.assertTrue(expectedN > 3 && expectedN <= 53);
//
//        // Run 1 in 1024 cases
//        final BooleanSupplier skip = createSkipSupplier(noSkips, 10);
//
//        // Evaluate zeta with larger N and support for sub-normal terms.
//        // The purpose of this test is to find the smallest n where the tail can converge before m.
//        // Accuracy when using small N is evaluated elsewhere.
//        final double eps = Math.scalb(1.0, -b);
//        // Limit N ~ M ~ P bits of precision
//        final Context context = Context.of(53, 53).withTailEpsilon(eps);
//
//        // Note negative samples will enumerate and this RNG may not be used.
//        final SplittableRandom rng = new SplittableRandom();
//        DoubleSupplier nextS;
//        if (samples < 0) {
//            nextS = createRange(samples, minS, maxS, uniform);
//        } else {
//            nextS = createSampler(rng, minS, maxS, uniform);
//        }
//
//        // Start below the expected N
//        int n = Math.min(3, expectedN - 1);
//
//        final int inc = samples < 0 ? 1 : -1;
//        for (int i = samples; i != 0; i += inc) {
//            final double s = nextS.getAsDouble();
//            // Tail term: (a+n)^-s * [ (s)_{2k-1} * (a+n)^-(2k-1) * B_2k/2k! ]
//            // For k<=M find (a+n) where the Pochammer term can cause tail divergence as it
//            // is a larger magnitude than the reduction. To compute magnitudes as the
//            // reciprocal this inverts (a+n)^-(2k-1) as (a+n)^(2k-1) and B_2k/2k! as 2k!/B_2k.
//            //
//            // First term: Check if larger
//            // (s)_1 >= (a+n)^(1+s) * 2k!/B_2k
//            // a+n = exp(log(s * B_2k/2k!) / (1+s))
//            //
//            // Successive terms: Check if the pochammer increase is larger than the decrease
//            // (s+2k-1)*(s+2k) >= (a+n)^2 * 2k!/B_2k / 2(k-1)!/B_2(k-1)
//            // a+n = sqrt((s+2k-1)*(s+2k) * 2(k-1)!/B_2(k-1) * B_2k/2k!)
//            //
//            // This only computes the (a+n) for the last term k=M.
//            // An assertion checks terms are descending magnitude up to this point.
//
//            // Cannot overflow for small m
//            final double p = (s + 2 * m - 3) * (s + 2 * m - 2);
//            final double apn = Math.sqrt(p * -RF[m - 2] * F[m - 1]);
//            // This is the value of (a+n) that prevents tail divergence at t[k],
//            // (i.e. where t[k] == t[k-1])
//            double[] t = getScaledTailTerms(m, apn, s);
//            // Sanity check for double precision
//            if (m <= 53) {
//                // Test the final terms are equal
//                if (Math.abs(t[m - 2]) > Double.MIN_NORMAL) {
//                    Assertions.assertEquals(Math.abs(t[m - 2]), Math.abs(t[m - 1]), Math.abs(t[m - 2]) * 1e-15);
//                }
//                // Test the terms reduce in magnitude
//                for (int k = 1; k < m - 1; k++) {
//                    Assertions.assertTrue(Math.abs(t[k - 1]) >= Math.abs(t[k]), "Tail not convergent");
//                }
//            }
//
//            // The aim is to choose large enough n so that t[k] is not required when
//            // the tail will diverge after t[k].
//            // We know (a+n) where the tail converges at M terms for s.
//            // Any a > (a+n) has a converging tail.
//            // Below this the tail will not converge. Ensure the M-th term of the tail
//            // is not required. Compute zeta(s, a) for a -> 0 using a reference
//            // in steps. For each a find the M-th tail term for a+n < ulp(zeta(s, a)).
//
//            // Too many representable values in [0, 0.5): use a spot check
//            for (final double a : new double[] {0x1p-53, 0x1p-43, 0x1p-33, 0.01, 0.25}) {
//                final double z = zeta(s, a, context);
//                if (z > 0x1p106) {
//                    // Zeta cannot be zero with a < 1
//                    continue;
//                }
//                // For comparison to the scaled tail term at the configured epsilon
//                final double stop = z * 0x1p106 * eps;
//                t = getScaledTailTerms(m, a + n, s);
//                while (!canConverge(t, stop)) {
//                    n++;
//                    if (n > expectedN) {
//                        if (expectedToFail) {
//                            return;
//                        }
//                        Assertions.fail(
//                            String.format("Exceeded expected N=%d, s=%s, a=%s, z=%s: t=%s",
//                                expectedN, s, a, z, Arrays.toString(t)));
//                    }
//                    t = getScaledTailTerms(m, a + n, s);
//                }
//            }
//            // Sample a in [0.5, a+n)
//            // Tail may be zero.
//            // First lower a until a tail exists.
//            double ua = apn;
//            while (t[0] == 0) {
//                ua -= 0.5;
//                t = getScaledTailTerms(1, ua, s);
//            }
//            DoubleSupplier nextA;
//            if (samples < 0) {
//                nextA = createRange(samples, 0.5, ua, uniform);
//            } else {
//                nextA = createSampler(rng, 0.5, ua, uniform);
//            }
//            for (int j = samples; j != 0; j += inc) {
//                if (skip.getAsBoolean()) {
//                    continue;
//                }
//                final double a = nextA.getAsDouble();
//                final double z = zeta(s, a, context);
//                if (z > 0x1p106 || z == 0) {
//                    // Scaled tail was non-zero but after scaling the zeta result is zero
//                    continue;
//                }
//                // For comparison to the scaled tail term at the configured epsilon
//                final double stop = z * 0x1p106 * eps;
//                t = getScaledTailTerms(m, a + n, s);
//                while (!canConverge(t, stop)) {
//                    n++;
//                    if (n > expectedN) {
//                        if (expectedToFail) {
//                            return;
//                        }
//                        Assertions.fail(
//                            String.format("Exceeded expected N=%d, s=%s, a=%s, z=%s: t=%s",
//                                expectedN, s, a, z, Arrays.toString(t)));
//                    }
//                    t = getScaledTailTerms(m, a + n, s);
//                }
//            }
//        }
//        Assertions.assertFalse(expectedToFail,
//            () -> String.format("Should fail M=%d, maxS=%s, N=%d", m, maxS, testN));
//    }

    /**
     * Test to identify the maximum (a+n) value for s where the tail can diverge within M terms.
     *
     * <P>When the tail is longer it can diverge (terms get larger). This occurs when s is
     * close to or above the (a+n) value. Large divergence creates error in the zeta evaluation.
     *
     * <p>This is a simple test that computes the value (a+n) where a tail of length M
     * is equal in the last two terms for chosen s. Any (a+n) above this will not
     * create large errors. The tail is asserted to converge up to the M-th term.
     *
     * <p>This test shows the N required to avoid divergence for the entire zeta domain
     * from a=0 when limited to a non-zero tail of size M. It does not evaluate whether
     * the N is optimum for speed or accuracy. A lower N and/or M will be faster but
     * divergence may occur in the tail for some part of the domain.
     *
     * <p>Note that the highest (a+n) values are for large s when the zeta result is non-zero.
     * This can use s in (1, MAX_VALUE] but a more realistic range before the tail terms
     * are zero is 150 to 250. When the tail is zero the zeta result may not be zero, but
     * tail divergence is not an issue so the test just evaluates the tail which is very fast.
     */
    @ParameterizedTest
    @CsvSource({
        // A longer tail requires a higher (a+n) to ensure it never diverges.

        // These parameters can be printed by this test when the reporting is on.
        // The report add 0.1 to the maximum N.

        // For the minimum S this is the N required so that a tail of length M does not diverge.
        // It does not evaluate whether a short tail will be accurate.
        "1.0000000000000002, 1.0000000000000002, false, 1, 53, 16.73", // s=1.0000000000000002
        "1.0000000000000002, 1.0000000000000002, false, 1, 26, 8.14", // s=1.0000000000000002
        "1.0000000000000002, 1.0000000000000002, false, 1, 18, 5.59", // s=1.0000000000000002
        "1.0000000000000002, 1.0000000000000002, false, 1, 15, 4.64", // s=1.0000000000000002
        "1.0000000000000002, 1.0000000000000002, false, 1, 12, 3.68", // s=1.0000000000000002
        // For the maximum S (found by search of large s where tail is supported)
        // this is the N required so that a tail of length M does not diverge.
        // Note that for M=53 the (a+n) < 49. Thus for the entire zeta domain from a=0
        // a tail of length 53 will never diverge using N=49.
        // Use of N=49, M=53 in the Context will not have large errors.
        "150.0, 250.0, false, 2500, 53, 49.87", // s=209.18367346935452
        "150.0, 250.0, false, 2500, 39, 46.10", // s=213.50540216082868
        "150.0, 250.0, false, 2500, 26, 42.67", // s=217.94717887151046
        "150.0, 250.0, false, 2500, 18, 40.59", // s=220.9083633452983
        "150.0, 250.0, false, 2500, 15, 39.82", // s=222.06882753097193
        "150.0, 250.0, false, 2500, 12, 39.06", // s=223.2693077230481
    })
    @Disabled("TODO: re-enable with reporting off to exercise the code")
    void testTailConvergenceLimit(double minS, double maxS, boolean uniform, int samples, int m,
            double testN) {
        Assertions.assertTrue(minS > 1);
        Assertions.assertTrue(maxS >= minS);
        Assertions.assertTrue(m > 0);
        Assertions.assertNotEquals(0, samples);

        final DoubleSupplier nextS = minS == maxS ? () -> minS : createRange(samples, minS, maxS, uniform);

        double maxapn = 0;
        double maxs = 1;

        for (int i = 0; i < samples; i++) {
            final double s = nextS.getAsDouble();
            // Tail term: (a+n)^-s * [ (s)_{2k-1} * (a+n)^-(2k-1) * B_2k/2k! ]
            // For k<=M find (a+n) where the Pochammer term can cause tail divergence as it
            // is a larger magnitude than the reduction. To compute magnitudes as the
            // reciprocal this inverts (a+n)^-(2k-1) as (a+n)^(2k-1) and B_2k/2k! as 2k!/B_2k.
            //
            // First term: Check if larger
            // (s)_1 >= (a+n)^(1+s) * 2k!/B_2k
            // a+n = exp(log(s * B_2k/2k!) / (1+s))
            //
            // Successive terms: Check if the pochammer increase is larger than the decrease
            // (s+2k-1)*(s+2k) >= (a+n)^2 * 2k!/B_2k / 2(k-1)!/B_2(k-1)
            // a+n = sqrt((s+2k-1)*(s+2k) * 2(k-1)!/B_2(k-1) * B_2k/2k!)
            //
            // This only computes the (a+n) for the last term k=M.
            // An assertion checks terms are descending magnitude up to this point.

            // Cannot overflow for small m
            final double p = (s + 2 * m - 3) * (s + 2 * m - 2);
            final double apn = Math.sqrt(p * -RF[m - 2] * F[m - 1]);
            // This is the value of (a+n) that prevents tail divergence at t[k],
            // (i.e. where t[k] == t[k-1])
            double[] t = getScaledTailTerms(m, apn, s);
            // Sanity check for double precision
            if (m <= 53) {
                // Test the final terms are equal
                if (Math.abs(t[m - 2]) > Double.MIN_NORMAL) {
                    Assertions.assertEquals(Math.abs(t[m - 2]), Math.abs(t[m - 1]), Math.abs(t[m - 2]) * 1e-15);
                }
                // Test the terms reduce in magnitude
                for (int k = 1; k < m - 1; k++) {
                    Assertions.assertTrue(Math.abs(t[k - 1]) >= Math.abs(t[k]), "Tail not convergent");
                }
            }

            // We know (a+n) after which any zeta evaluation using a tail of M will not diverge.
            // Check if the tail can be used. We could evaluate zeta here with sub-normal support.
            // Instead we check if the tail terms can be used.
            if (t[0] == 0) {
                // With ascending s no more tail computation is possible
                // (all tail terms for larger s and (a+n) will also be zero).
                // If the tail * 2^106 is zero then the zeta evaluation is
                // zero.
                break;
            }

            Assertions.assertTrue(testN > apn,
                () -> String.format("M=%d, s=%s, (a+n)=%s, N=%s", m, s, apn, testN));

            if (maxapn < apn) {
                maxapn = apn;
                maxs = s;
            }
        }
        // Print out the format for the arguments. Add 0.1 to the a+n so the test passes.
        report("\"%s, %s, %b, %d, %d, %.2f\", // s=%s%n",
            minS, maxS, uniform, samples, m, maxapn + 0.1, maxs);
    }

    // TODO:
    // Create the function and plot the score over the domain of zeta.
    // Can use the same plotting as for the planned error plot.
    // Should be easy as getScaledTailTerms accepts real (a+n).
    // Effectively evaluate zeta. Then bracket getScaledTail terms
    // with variable n until it can converge. It will show the hotspot
    // in the domain for convergence issues.

    // Function goals
    //
    // [1] We want the tail to always converge within M when used.
    // Tested in testTailConvergence2.
    //
    // [2] We want to never rely on requiring an accurate tail T.
    // TODO: Untested
    //
    // The first tail term should always be below the magnitude of zeta
    // for all s and a:
    // (a+n)^-(1+s) * s / 12 < zeta(s, a)
    //
    // Possible approximation that could be solved:
    // (a+n)^-(1+s) * s / 12 < a^-s + (a+1)^(1-s)/(s-1)
    // Convergence is slowest at large a=2^53
    // Maximum s to support at a=2^53
    // (2^53)^-s = 2^-1075 (effectively zero)
    // s = 1075 / 53 = 20.28
    // As s reduces the tail is more important.
    // find n where (a+n)^(1-s)/(s-1) = 0.5 * zeta(s, a) and the tail converges.
    //
    // slowest convergence s = 1 + 2^-52
    // fastest convergence s = 20.28
    // critical convergence I ~ 0.5 * zeta(s, a)
    // find n where (a+n)^(1-s)/(s-1) = 0.5 * zeta(s, a) and the tail converges in m terms at a=0


    // TODO: Write an equivalent for the DD version.
    // To maximise (a+n) requires fixed a.
    // But s is not univariate for an optimiser. We can enumerate s.

    /**
     * A test to search for the maximum n required to converge the tail.
     *
     * <ul>
     * <li>When a is much larger than s then the tail cannot realistically diverge
     * with a fixed length of M terms.
     * <li>When s is much larger than a then the series converges within N terms
     * and there is no tail.
     * <li>Between these extremes is a point where the tail can diverge unless the
     * series is evaluated to a higher number of terms N. This increases the current
     * sum's magnitude in relation to the magnitude of the tail.
     *
     * <p>To search the entire parameter space (s, a) requires use of an optimiser for
     * a function of (s, a) to maximise n. Here we sample random a within the domain
     * and optimise a univariate function of s to n as a real value. This function
     * is itself a binary search within a supported n=[1, maxN] for the smallest
     * n where the tail can converge.
     *
     * <p>The highest n occurs with larger s where {@code s > a}. This is limited by
     * the tail becoming zero as zeta approaches zero. So the bound on a only
     * requires a small range.
     *
     * <p>Note this test provides a minimum bound on N for a zeta evaluation using M
     * tail terms. It does not assess the accuracy.
     */
    @ParameterizedTest
    @CsvSource({
        // Note:
        // Worst case for a=0 is to use N where convergence is possible for a=1
        // and use (N+1). However when a -> 0 the usage of the tail reduces as
        // a^-s increasingly dominates the result when both (a+1)^-s can be added and
        // I = (a+1)^-s * (a+1) / (s-1) is not significant.
        // The largest tail usage is for large a.
        // No requirement to test down to a=0.

        // These parameters can be printed by this test when the reporting is on.
        // The report add 0.1 to the maximum N.

        // TODO - Add some tests that fail.
        // Increase speed when not reporting with lower epsilon.
        // Repeat with much higher samples.
        // Cross-verify with real data from the domain.

        "25.0, 130.0, false, 250, 8, 53, 9.78", // (159.0228355327598, 95.58232931726678) = 1.192e-283 * 2^-106 = 1.470e-315 : t_0=2.656e-291 (z * 2^-25.42)
        "25.0, 130.0, false, 250, 10, 53, 7.56", // (172.10361659747323, 66.5783132530103) = 1.386e-282 * 2^-106 = 1.709e-314 : t_0=2.874e-291 (z * 2^-28.85)
        "25.0, 130.0, false, 250, 12, 53, 6.60", // (182.3319254903897, 51.732931726907005) = 2.807e-281 * 2^-106 = 3.460e-313 : t_0=6.090e-291 (z * 2^-32.10)
        "25.0, 130.0, false, 250, 15, 53, 6.02", // (194.34071488630175, 39.43775100401567) = 5.779e-279 * 2^-106 = 7.123e-311 : t_0=3.246e-291 (z * 2^-40.70)
        "25.0, 130.0, false, 250, 26, 53, 5.86", // (203.45493627683237, 32.502008032128245) = 2.016e-276 * 2^-106 = 2.485e-308 : t_0=3.398e-291 (z * 2^-49.08)
        "25.0, 130.0, false, 250, 53, 53, 5.86", // (203.45493627683217, 32.502008032128245) = 2.016e-276 * 2^-106 = 2.485e-308 : t_0=3.398e-291 (z * 2^-49.08)
        "25.0, 130.0, false, 250, 15, 54, 6.16", // (193.47877526730463, 40.06827309236907) = 6.382e-279 * 2^-106 = 7.867e-311 : t_0=3.231e-291 (z * 2^-40.85)
        "25.0, 130.0, false, 250, 26, 54, 5.88", // (204.29789206451426, 31.62048192771072) = 2.948e-275 * 2^-106 = 3.634e-307 : t_0=1.365e-290 (z * 2^-50.94)
        "25.0, 130.0, false, 250, 15, 55, 6.29", // (189.4338618296996, 43.85140562248948) = 7.379e-280 * 2^-106 = 9.096e-312 : t_0=3.164e-291 (z * 2^-37.76)
        "25.0, 130.0, false, 250, 26, 55, 6.08", // (203.96998643693334, 31.93574297188742) = 1.210e-275 * 2^-106 = 1.491e-307 : t_0=3.407e-291 (z * 2^-51.66)
        // Critical size M=15 to converge tail at 53-55 bits precision is ~ n=6
        // Check higher M
        "25.0, 130.0, false, 250, 17, 54, 5.89", // (198.60538165878268, 35.02409638554185) = 1.553e-275 * 2^-106 = 1.914e-307 : t_0=3.980e-289 (z * 2^-45.15)
        "25.0, 130.0, false, 250, 18, 54, 5.87", // (201.4685639548269, 33.13253012048165) = 4.234e-275 * 2^-106 = 5.219e-307 : t_0=1.615e-289 (z * 2^-47.90)
        "25.0, 130.0, false, 250, 17, 55, 6.10", // (193.89624860931625, 39.75301204819237) = 6.322e-279 * 2^-106 = 7.793e-311 : t_0=3.238e-291 (z * 2^-40.83)
        "25.0, 130.0, false, 250, 18, 55, 6.10", // (201.32469559214005, 33.76305220883505) = 1.575e-276 * 2^-106 = 1.942e-308 : t_0=3.362e-291 (z * 2^-48.73)
        // Converge tail beyond 10-bits of the result ~ n=7
        "25.0, 130.0, false, 250, 18, 63, 7.12", // (192.77329062798356, 39.75301204819237) = 3.954e-277 * 2^-106 = 4.873e-309 : t_0=6.439e-291 (z * 2^-45.80)
        "25.0, 130.0, false, 250, 26, 63, 6.96", // (202.91004799242464, 31.77811244979907) = 1.297e-273 * 2^-106 = 1.599e-305 : t_0=3.389e-291 (z * 2^-58.41)

        // double-double precision
        // This is optimistic as the tail terms may become zero due to underflow.
        // The DD implementation does not underflow.
        "25.0, 130.0, false, 250, 26, 106, 12.47", // (182.8974681390024, 44.79718875501958) = 8.079e-271 * 2^-106 = 9.958e-303 : t_0=6.109e-291 (z * 2^-66.84)
        "25.0, 130.0, false, 250, 53, 106, 11.70", // (197.23117481581144, 31.30522088353402) = 8.469e-264 * 2^-106 = 1.044e-295 : t_0=6.588e-291 (z * 2^-90.05)
        "25.0, 130.0, false, 250, 26, 108, 12.86", // (179.34483214935423, 49.5261044176701) = 9.155e-273 * 2^-106 = 1.128e-304 : t_0=2.995e-291 (z * 2^-61.41)
        "25.0, 130.0, false, 250, 53, 108, 11.90", // (195.92410211834715, 32.186746987951544) = 3.311e-264 * 2^-106 = 4.081e-296 : t_0=3.272e-291 (z * 2^-89.71)
    })
    @Disabled("TODO: re-enable with reporting off to exercise the code")
    void testTailConvergence(double minA, double maxA, boolean uniform, int samples, int m,
            int b, double testN) {
        // Negative N for tests that should fail
        final boolean expectedToFail = testN < 0;
        final double expectedN = Math.abs(testN);

        Assertions.assertTrue(minA > 0x1p-53);
        Assertions.assertTrue(maxA > minA);
        Assertions.assertTrue(m > 0);
        Assertions.assertNotEquals(0, samples);
        Assertions.assertTrue(b > 40);
        Assertions.assertTrue(expectedN > 3 && expectedN <= 53);

        // Evaluate zeta with larger N and support for sub-normal terms.
        // The purpose of this test is to find the smallest n where the tail can converge before m.
        // Accuracy when using small N is evaluated elsewhere.
        final double eps = Math.scalb(1.0, -b);
        final Context context = Context.DOUBLE_REF
            .withEpsilon(eps)
            .addOptions(Context.SCALED_RESULT);

        double n = 0;
        double[] max = {};

        // For selected a in the supported range: [2^-1023, 2^53]
        // Search for s where (a+n) to converge the tail is the maximum.
        // Caution:
        // Lowering the convergence tolerance increases speed.
        // The result is only required to find an integer so a few digits
        // is sufficient. When the result is close to an integer then the
        // tolerance can be raised to check to higher accuracy.

        // when not reporting change epsilon to 1e-3
        final double relativeTolerance = 1e-15;
        final BrentOptimizer optimizer = new BrentOptimizer(relativeTolerance, Math.ulp(1.0));

        // The maximum n is always at the upper limit of a.
        // So run in ascending order. When there is nothing to optimise then stop.
        final DoubleSupplier nextA = createRange(samples, minA, maxA, uniform);
        for (int i = 0; i < samples; i++) {
            final double a = nextA.getAsDouble();

            // Find the largest n for (a+n) used in tail convergence at point a.
            // Function to maximise is s -> n.
            final DoubleUnaryOperator fun = s -> {
                final double z = zeta(s, a, context);
                // Note the result is scaled 2^106
                if (z > LARGE_T0 * UPSCALE_106 || z == 0) {
                    // Only occurs with a < 0. s is too large. No tail usage.
                    return 0;
                }
                // Find a+n required for tail convergence.
                // Search n in [1, N] where N is used by the zeta reference.
                final double stop = z * eps;
                double l = 1;
                double u = context.getN();
                // Converge to higher accuracy than the solver is using
                final double tol = relativeTolerance * 0.5;
                while ((u - l) > u * tol) {
                    double middle = (l + u) * 0.5;
                    double[] t = getScaledTailTerms(m, a + middle, s);
                    if (canConverge(t, stop)) {
                        u = middle;
                    } else {
                        l = middle;
                    }
                    // Safety check to avoid infinite loop when the relative tolerance
                    // is too low. Stop when 1 ulp apart.
                    if (Math.nextUp(l) == u) {
                        break;
                    }
                }
                // u is the smallest n that could converge for this s
                return u;
            };

            // Optimization start point:
            //
            // Find where a tail can be used with n=1.
            // We want the tail to overlap with the sum (S+I) at the configured epsilon.
            //
            // This function knows the highest use of the tail is at larger a
            // where s > a and zeta(s, a) -> 0. So the bounds on s can be fixed
            // where zeta(s, a) is definitely zero and s is much larger.
            // The start s can be set to ~a and increased until the tail is used.
            // This can be input to the optimiser.
            // Note:
            // The I term represents all terms to infinity that are not summed in n-1 terms.
            // I ~ zeta(s, a+n)
            // I = (a+n)^-s * (a+n) / (s-1)
            // First term of zeta(s, a+n) = (a+n)^-s.
            // When the I term equals this value then the series converges in n terms.
            // (a+n)^-s ~ (a+n)^-s * (a+n) / (s-1)
            // (a+n) = (s-1)
            // For n=1: (a+1) = (s-1) : s = a+2
            final double minS = Math.nextUp(1.0);
            final double maxS = 400;
            double startS = a + 2;

            // Increase s until the function is higher
            double n0 = fun.applyAsDouble(startS);
            while (n0 < 1.1) {
                startS += 1;
                if (startS > maxS) {
                    Assertions.assertNotEquals(0, n,
                        () -> String.format("Nothing to optimize at min a: M=%d, a=%s%n", m, minA));
                    break;
                }
                n0 = fun.applyAsDouble(startS);
            }
            if (startS > maxS) {
                // Reached the upper limit
                break;
            }

            // TODO - Investigate this
            // Highest tail usage is where the result ~ MIN_NORMAL.
            // Need better resolution at high a.
            // This is where the scaled result in double-double precision does not
            // overlap MIN_NORMAL. Is this coincidence.
            // A plot of the used M across the domain is required to see hot spots.

            final UnivariatePointValuePair point = optimizer.optimize(GoalType.MAXIMIZE, new SearchInterval(minS, maxS, startS),
                 new UnivariateObjectiveFunction(fun::applyAsDouble), new MaxEval(10000));
            final double s = point.getPoint();
            n0 = point.getValue();
            // Check that use of n above this threshold matches the expected result
            final double z = zeta(s, a, context);
            // Add some tolerance
            final int nn = (int) Math.ceil(n0 + 0.05);
            final double zn = zeta(s, a, context.withN(nn));
            // When n is very low the result can differ a few ULP
            final int ulp = nn <= 5 ?
                10 :
                // When the scaled result is < 2^53 * sub-normal the result is zero.
                // Check the computation well below this level.
                (z < 0x1p10 * Double.MIN_NORMAL) ? 5 : 1;
            TestUtils.assertEquals(z, zn, ulp,
                String.format("zeta(%s, %s) (n=%d, m=%d) : %s : %s != %s (n=%d; %s)",
                    s, a, context.getN(), m, z * DOWNSCALE_106, z, zn, nn, n0));
            if (n < n0) {
                n = n0;
                max = new double[] {s, a, z, n0};
                if (n > expectedN) {
                    if (expectedToFail) {
                        return;
                    }
                    Assertions.fail(
                        String.format("A=[%s, %s) M=%d : Exceeded expected N=%s < %s at zeta(%s, %s)",
                            minA, maxA, m, expectedN, n, s, a));
                }
            }
            // TODO - remove this
//            report("%25s  %25s, %25s + %25s = %s * 2^106 = %s%n", startS, s, a, n0, z * DOWNSCALE_106, z);
        }

        if (doReporting()) {
            final double s = max[0];
            final double a = max[1];
            final double z = max[2];
            // Here the M-th scaled tail term is < z * eps
            // Report magnitude difference in bits for the first term:
            // log2(z / t_0)
            // log2(z) - log2(t_0)
            final double[] t = getScaledTailTerms(1, a + n, s);
            final double bits = (Math.log(z) - Math.log(t[0])) / Math.log(2);
            // Print out the format for the arguments. Add 0.1 to the N so the test passes.
            report("\"%s, %s, %b, %d, %d, %d, %.2f\", // (%s, %s) = %.4g * 2^-106 = %.4g : t_0=%.4g (z * 2^-%.2f)%n",
                minA, maxA, uniform, samples, m, b, n + 0.1,
                s, a, z, z * DOWNSCALE_106, t[0], bits);
        }
        if (expectedToFail) {
            Assertions.fail(String.format("A=[%s, %s) M=%d : Expected to fail N=%s > %s at zeta(%s, %s)",
                    minA, maxA, m, expectedN, n, max[0], max[1]));
        }
    }

    /**
     * Test if the tail can converge on the provided stop magnitude.
     *
     * @param t Tail terms.
     * @param stop Stop magnitude
     * @return true if the tail converges
     */
    private static boolean canConverge(double[] t, double stop) {
        for (int k = 0; k < t.length; k++) {
            // Tail terms alternate sign
            if (Math.abs(t[k]) <= stop) {
                return true;
            }
        }
        return false;
    }

    /**
     * For a given (s, a), test if convergence is possible in the tail series T within M
     * terms to double-double precision using the configured N for the series sum S.
     *
     * <p>This id the DD equivalent of
     * {@link #testTailConvergence(double, double, boolean, int, int, int, int)}.
     *
     * <p>The test purpose is to assert that an implementation is possible using N and M.
     * It does not assess the error of such an implementation. In practice too low an N
     * can have significant error if the tail diverges.
     *
     * <p>This enumerates integer {@code s > 1}.
     *
     * <p>This test is slow when enumerating all supported s. Tests that should pass are
     * configured to skip samples from a when not in reporting mode. Skipping is periodic
     * with a random start. When run many times this should visit all points since the
     * samples are deterministic. Tests that fail as N is too low run without skipping.
     */
    @ParameterizedTest
    @CsvSource({
        // Limit of s.
        // Set using 2^-s where the full precision of the result of any term (a+k)^-s
        // is below the min double value:
        // double 1075
        // double-double 1075+53 = 1128
        // Maximum s used in the total cancellation case (only requires double precision)
        // 1837

        // Enumerate and random sampling when expected to pass.
        // Timings when no reporting is configured are < 1s per test.

        // Note: N ~ M ~ P for P-bits of precision
        // For double precision
        "1837, false, -250, 53, 53, -5",
        "1837, false, -250, 53, 53, 6",
        "1837, false, 250, 53, 53, 6",
        "1837, false, -250, 13, 53, -6",
        "1837, false, -250, 13, 53, 7",
        "1837, false, 250, 13, 53, 7",
        // double-double precision
        "1128, false, -250, 106, 106, -11",
        "1128, false, -250, 106, 106, 12",
        "1128, false, 250, 106, 106, 12",
        "1128, false, -250, 26, 106, -12",
        "1128, false, -250, 26, 106, 13",
        "1128, false, 250, 26, 106, 13",
        // quad-double precision (for the BigDecimal implementation testing)
        "1128, false, -250, 106, 212, -23",
        "1128, false, -250, 106, 212, 24",
        "1128, false, 250, 106, 212, 24",
        "1128, false, -250, 53, 212, -24",
        "1128, false, -250, 53, 212, 25",
        "1128, false, 250, 53, 212, 25",
    })
    @Disabled("TODO: re-enable when development of the DD method continues")
    void testTailConvergenceDD(int maxS, boolean uniform, int samples, int m,
            int b, int testN) {
        // Negative N for tests that should fail (run all cases)
        final boolean expectedToFail = testN < 0;
        final boolean noSkips = doReporting() || expectedToFail;
        final int expectedN = Math.abs(testN);

        Assertions.assertTrue(maxS > 1);
        Assertions.assertTrue(m > 0);
        Assertions.assertNotEquals(0, samples);
        Assertions.assertTrue(b > 40);
        Assertions.assertTrue(expectedN > 3 && expectedN <= 106);

        // Run 1 in 1024 cases
        final BooleanSupplier skip = createSkipSupplier(noSkips, 10);

        // Evaluate zeta with larger N and support for sub-normal terms.
        // The purpose of this test is to find the smallest n where the tail can converge before m.
        // Accuracy when using small N is evaluated elsewhere.
        final double eps = Math.scalb(1.0, -b);
        // Limit N ~ M ~ P bits of precision
        final Context context = Context.of(Math.min(106, expectedN * 3), 106).withEpsilon(eps);

        // Note negative samples will enumerate and this RNG may not be used.
        final SplittableRandom rng = new SplittableRandom();

        // Start below the expected N
        int n = Math.min(3, expectedN - 1);
        // For fractional representations
        final int[] et = new int[m];
        final int[] exp = {0};

        final int inc = samples < 0 ? 1 : -1;
        for (int s = 2; s <= maxS; s++) {
            // This follows the logic of the double precision test using DD arithmetic.
            // The computation of (a+n) that creates equal magnitude updates is limited
            // to the M-th term.

            // Cannot overflow for small m
            final long p = (s + 2L * m - 3) * (s + 2L * m - 2);
            // Note F factors alternate signs so 1 negation creates a positive.
            final DD apn = FDD[m - 1].divide(FDD[m - 2].negate()).multiply(DD.of(p)).sqrt();
            // Check against the simpler double version
            TestUtils.assertEquals(Math.sqrt(p * -RF[m - 2] * F[m - 1]), apn.hi(), 10);

            // This is the value of (a+n) that prevents tail divergence at t[k]
            // (the value of (a+n) where t[k] == t[k-1])
            DD[] t = getTailTerms(m, apn, s, et);
            // Sanity check against the simpler double version ...
            if (s < 100) {
                final int ss = s;
                final double[] tt = getScaledTailTerms(Math.min(m, 3), apn.hi(), s);
                for (int k = 0; k < tt.length; k++) {
                    if (Math.abs(tt[k]) < Double.MIN_NORMAL) {
                        break;
                    }
                    // The double tail terms are scaled by 2^106
                    TestUtils.assertEquals(tt[k], Math.scalb(t[k].hi(), 106 + et[k]), 100, null,
                        () -> String.format("Mismatch with double version: s=%d, a=%s", ss, apn.hi()));
                }
            }

            // Test the final terms are equal
            Assertions.assertEquals(Math.abs(t[m - 2].hi()), Math.abs(t[m - 1].hi()));
            Assertions.assertEquals(et[m - 2], et[m - 1]);
            // Test the terms reduce in magnitude
            for (int k = 1; k < m - 1; k++) {
                Assertions.assertTrue(et[k - 1] > et[k] ||
                    Math.abs(t[k - 1].hi()) >= Math.abs(t[k].hi()), "Tail not convergent");
            }

            // Too many representable values in [0, 0.5): use a spot check
            for (final double a : new double[] {0x1p-53, 0x1p-43, 0x1p-33, 0.01, 0.25}) {
                final DD z = zeta(s, DD.of(a), null, exp, context);
                // For comparison to the scaled tail term at the configured epsilon
                final int stop = exp[0] - b;
                t = getTailTerms(m, DD.ofSum(a, n), s, et);
                while (!canConverge(et, stop)) {
                    n++;
                    if (n > expectedN) {
                        if (expectedToFail) {
                            return;
                        }
                        Assertions.fail(
                            String.format("Exceeded expected N=%d, s=%s, a=%s, z=%s * 2^%d: t=%s",
                                expectedN, s, a, z, exp[0], Arrays.toString(et)));
                    }
                    t = getTailTerms(m, DD.ofSum(a, n), s, et);
                }
            }
            // Sample a in [0.5, a+n)
            // A tail will always be non-zero due to use of the fractional representation
            // Lower a until a 106-bit double-double cannot be added to Double.MIN_VALUE.
            double ua = apn.hi();
            while (et[0] < -1075 - 106) {
                ua -= 0.5;
                t = getTailTerms(m, DD.of(ua), s, et);
            }
            DoubleSupplier nextA;
            if (samples < 0) {
                // Negative samples: enumerate |samples| values
                nextA = createRange(-samples, 0.5, ua, uniform);
            } else {
                nextA = createSampler(rng, 0.5, ua, uniform);
            }
            for (int j = samples; j != 0; j += inc) {
                if (skip.getAsBoolean()) {
                    continue;
                }
                final double a = nextA.getAsDouble();
                final DD z = zeta(s, DD.of(a), null, exp, context);
                // For comparison to the scaled tail term at the configured epsilon
                final int stop = exp[0] - b;
                t = getTailTerms(m, DD.ofSum(a, n), s, et);
                while (!canConverge(et, stop)) {
                    n++;
                    if (n > expectedN) {
                        if (expectedToFail) {
                            return;
                        }
                        Assertions.fail(
                            String.format("Exceeded expected N=%d, s=%s, a=%s, z=%s * 2^%d: t=%s",
                                expectedN, s, a, z, exp[0], Arrays.toString(et)));
                    }
                    t = getTailTerms(m, DD.ofSum(a, n), s, et);
                }
            }
        }
        Assertions.assertFalse(expectedToFail,
            () -> String.format("Should fail M=%d, maxS=%s, N=%d", m, maxS, testN));
    }

    /**
     * Test if the tail can converge on the provided stop magnitude.
     *
     * @param t Exponent of the tail terms.
     * @param stop Exponent of the stop magnitude
     * @return true if the tail converges
     */
    private static boolean canConverge(int[] t, int stop) {
        for (int k = 0; k < t.length; k++) {
            if (t[k] < stop) {
                return true;
            }
        }
        return false;
    }

    /**
     * Model of the convergence of the Euler-Maclaurin tail of zeta(s, a) at x = a + n
     * after a forward sum of n terms. All quantities are logarithms, so no term can
     * underflow or overflow for any s or a.
     *
     * <p>The k-th tail term is {@code T_k = |B_2k| / (2k)! (s)_(2k-1) x^-(s+2k-1)}.
     * Dividing by the integral term {@code x^(1-s) / (s-1)} removes the power:
     * <pre>
     * R_k(s, x) = |B_2k| / (2k)! (s-1)_(2k) x^-2k
     * </pre>
     * <p>with {@code |B_2k| / (2k)! = 2 zeta(2k) / (2 pi)^2k}. The result relative to
     * the integral term is
     * <pre>
     * w = (s-1) x^(s-1) zeta(s, a)
     * </pre>
     * <p>A tail of at most M significant terms (terms that can change the result) can
     * be truncated at relative precision eps if, for some {@code k <= M + 1}:
     * <pre>
     * R_k(s, x) <= eps * w
     * </pre>
     * <p>Term k cannot change the result and is omitted; it is evaluated to stop the
     * tail. This is the convergence test of the implementations divided by x^(1-s).
     * They compare the term to the result without the tail, which is up to 1 bit
     * stricter (the converging tail is positive and below the first term).
     *
     * <p>R_k decreases with x and w increases with x, so the test is monotone in
     * x = a + n for real n. For {@code w = 1} (the tail dominates) the smallest x has a
     * closed form per k: {@code x_k = (|B_2k| / (2k)! (s-1)_(2k) / eps)^(1/2k)}.
     */
    private static final class TailModel {
        /** log(2 pi). */
        private static final double LOG_2PI = Math.log(2 * Math.PI);
        /** Cache of log(|B_2k| / (2k)!) for k = 1, 2, ... (index k-1). */
        private static double[] logF = {};

        /** The value s. */
        private final double s;
        /** log(s - 1). */
        private final double logSm1;
        /** log(|B_2k| / (2k)! (s-1)_(2k)) for k = 1..M+1 (index k-1). */
        private final double[] c;

        /**
         * @param s the value s
         * @param m the maximum number of significant tail terms M
         */
        TailModel(double s, int m) {
            this.s = s;
            logSm1 = Math.log(s - 1);
            // Terms 1..M can be added; term M + 1 can stop the tail
            final int terms = m + 1;
            final double[] f = getLogF(terms);
            c = new double[terms];
            // log (s-1)_(2k) = sum_{i<2k} log(s-1+i)
            double lp = 0;
            double t = s - 1;
            for (int k = 0; k < terms; k++) {
                lp += Math.log(t) + Math.log(t + 1);
                t += 2;
                c[k] = f[k] + lp;
            }
        }

        /**
         * Gets log(|B_2k| / (2k)!) for k = 1..m (index k-1).
         *
         * @param m the number of terms
         * @return the factors
         */
        private static synchronized double[] getLogF(int m) {
            if (logF.length < m) {
                final double[] f = Arrays.copyOf(logF, m);
                for (int k = logF.length; k < m; k++) {
                    final int k2 = 2 * (k + 1);
                    f[k] = Math.log(2 * RiemannZeta.value(k2)) - k2 * LOG_2PI;
                }
                logF = f;
            }
            return logF;
        }

        /**
         * Find the term k with the minimum log(R_k) at x.
         *
         * @param lx log(x)
         * @return k (1-based)
         */
        int minK(double lx) {
            int k = 0;
            double min = logR(1, lx);
            for (int i = 1; i < c.length; i++) {
                final double v = logR(i + 1, lx);
                if (v < min) {
                    min = v;
                    k = i;
                }
            }
            return k + 1;
        }

        /**
         * Compute log(R_k) at x.
         *
         * @param k the term (1-based)
         * @param lx log(x)
         * @return log(R_k)
         */
        double logR(int k, double lx) {
            return c[k - 1] - 2 * k * lx;
        }

        /**
         * The smallest x where the tail converges within M terms when the tail
         * dominates the result (w = 1).
         *
         * @param logEps log(eps)
         * @return x*
         */
        double xStar(double logEps) {
            double min = Double.POSITIVE_INFINITY;
            for (int i = 0; i < c.length; i++) {
                min = Math.min(min, (c[i] - logEps) / (2 * (i + 1)));
            }
            return Math.exp(min);
        }

        /**
         * Test if the tail at x converges to the relative precision eps.
         *
         * @param x the value x = a + n
         * @param logZeta log(zeta(s, a))
         * @param logEps log(eps)
         * @return true if converged
         */
        boolean converged(double x, double logZeta, double logEps) {
            final double lx = Math.log(x);
            // log(eps * w)
            final double stop = logEps + logSm1 + (s - 1) * lx + logZeta;
            return logR(minK(lx), lx) <= stop;
        }

        /**
         * Find the smallest integer n >= 0 where the tail at x = a + n converges to the
         * relative precision eps.
         *
         * @param a the value a
         * @param logZeta log(zeta(s, a))
         * @param logEps log(eps)
         * @param maxN the maximum n
         * @return n (or -1 if n > maxN)
         */
        int minN(double a, double logZeta, double logEps, int maxN) {
            for (int n = 0; n <= maxN; n++) {
                if (converged(a + n, logZeta, logEps)) {
                    return n;
                }
            }
            return -1;
        }

        /**
         * Find the smallest real n where the tail at x = a + n converges to the
         * relative precision eps, given the smallest integer n.
         * Uses bisection in (n - 1, n] (the test is monotone in x).
         *
         * @param a the value a
         * @param logZeta log(zeta(s, a))
         * @param logEps log(eps)
         * @param n the smallest integer n
         * @return real n
         */
        double realN(double a, double logZeta, double logEps, int n) {
            if (n == 0) {
                return 0;
            }
            // lo fails, hi converges
            double lo = n - 1;
            double hi = n;
            while (hi - lo > 1e-6) {
                final double mid = (lo + hi) * 0.5;
                if (converged(a + mid, logZeta, logEps)) {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            return hi;
        }

        /**
         * Compute log(zeta(s, a)) with relative accuracy ~2^-60 in zeta.
         * Uses the forward sum until the tail converges (exact Euler-Maclaurin bracket),
         * or the remainder bound is negligible.
         *
         * @param a the value a
         * @return log(zeta(s, a))
         */
        double logZeta(double a) {
            final double logEps = -60 * Math.log(2);
            double logS = Double.NEGATIVE_INFINITY;
            // The limit on n is a guard on the runtime. Realistic n is less than 100
            // (max 28 for zeta and psi domains with s up to 1e12).
            for (int n = 0; n < (1 << 24); n++) {
                final double x = a + n;
                final double lx = Math.log(x);
                // Integral term: x^(1-s) / (s-1)
                final double logI = (1 - s) * lx - logSm1;
                final int kk = minK(lx);
                if (logR(kk, lx) <= logEps) {
                    // Bracket * (s-1): 1 + (s-1)/(2x) + sum_k (-1)^(k+1) R_k
                    double b = 0;
                    for (int k = kk; k >= 1; k--) {
                        final double t = Math.exp(logR(k, lx));
                        b += (k & 1) == 1 ? t : -t;
                    }
                    b += (s - 1) / (2 * x);
                    return logAddExp(logS, logI + Math.log1p(b));
                }
                // Remainder exit: tail <= x^(1-s) / (s-1) + x^-s
                if (logI + Math.log1p((s - 1) / x) <= logS + logEps) {
                    return logAddExp(logS, logI);
                }
                logS = logAddExp(logS, -s * lx);
            }
            throw new AssertionError("logZeta did not converge: s=" + s + ", a=" + a);
        }

        /**
         * Find the a where log(zeta(s, a)) = target. Zeta is strictly decreasing in a.
         * The result is clipped to [MIN_VALUE, MAX_VALUE].
         *
         * @param target the target log(zeta)
         * @return a
         */
        double solveA(double target) {
            // Bisection on log2(a)
            double lo = -1074;
            double hi = Math.log(Double.MAX_VALUE) / Math.log(2);
            if (logZeta(Double.MIN_VALUE) <= target) {
                return Double.MIN_VALUE;
            }
            if (logZeta(Double.MAX_VALUE) >= target) {
                return Double.MAX_VALUE;
            }
            for (int i = 0; i < 64; i++) {
                final double mid = (lo + hi) * 0.5;
                if (logZeta(Math.pow(2, mid)) > target) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            return Math.min(Double.MAX_VALUE, Math.pow(2, (lo + hi) * 0.5));
        }

        /**
         * Compute log(exp(p) + exp(q)): the log of a sum of two values given as logs.
         *
         * <p>p and q are logs of values that can be far outside the double range
         * (e.g. log(2^-8500)), so exp(p) and exp(q) cannot be formed directly. Factor out
         * the larger value, with {@code max = max(p, q)} and {@code min = min(p, q)}:
         * <pre>
         * log(exp(p) + exp(q)) = log(exp(max) * (1 + exp(min - max)))
         *                      = max + log(1 + exp(min - max))
         * </pre>
         * <p>{@code d = min - max <= 0}, so {@code exp(d)} is in [0, 1] and cannot
         * overflow; if it underflows to 0 the smaller value is negligible and the result
         * is max.
         *
         * @param p the log of the first value
         * @param q the log of the second value
         * @return log(exp(p) + exp(q))
         */
        static double logAddExp(double p, double q) {
            // Zero term: log(0) = -inf. Also avoids NaN from -inf - -inf.
            if (p == Double.NEGATIVE_INFINITY) {
                return q;
            }
            if (q == Double.NEGATIVE_INFINITY) {
                return p;
            }
            final double max = Math.max(p, q);
            return max + Math.log1p(Math.exp(Math.min(p, q) - max));
        }
    }

    /**
     * Test the log(zeta) of the tail model against reference contours.
     * The model is used to define the domain of {@link #testTailConvergenceModel}.
     *
     * @param filename the reference file
     */
    @ParameterizedTest
    @ValueSource(strings = {"hzeta_is_2p-1075.csv", "hzeta_is_2p108.csv", "hzeta_2p-1075.csv",
        "hzeta_rs_2p108.csv"})
    void testTailModelLogZeta(String filename) {
        // Maximum number of tail terms M: a realistic tail size for the zeta implementation
        // (the double-double Context implementations use M = 30)
        final int m = 30;
        final double ln2 = Math.log(2);
        double max = 0;
        try (DataReader in = new DataReader(filename)) {
            while (in.next()) {
                final double s = in.getDouble(0);
                final double a = in.getDouble(1);
                final double expected = log2(in.getBigDecimal(2));
                final double actual = new TailModel(s, m).logZeta(a) / ln2;
                final double d = Math.abs(actual - expected);
                max = Math.max(max, d / Math.abs(expected));
                Assertions.assertEquals(expected, actual, Math.abs(expected) * 1e-13,
                    () -> String.format("log2 zeta(%s, %s)", s, a));
            }
        } catch (final IOException ex) {
            Assertions.fail("Failed to load data: " + filename, ex);
        }
        report("%s: max relative error in log2(zeta) %.3g%n", filename, max);
    }

    /**
     * Compute log2 of a positive BigDecimal (also outside the double range).
     *
     * @param v the value
     * @return log2(v)
     */
    private static double log2(BigDecimal v) {
        // v = u * 10^-scale. log2(u) = log2(u >> shift) + shift.
        // Keep 62 significant bits of u. This is not a limit on the precision of the log:
        // any number of bits from 54 to 1023 works. Fewer than 1024 bits so doubleValue()
        // cannot overflow (u above ~308 digits); more than the 53 bits of a double so the
        // truncation by the shift (relative error < 2^-61) is below double precision.
        final BigInteger u = v.unscaledValue();
        final int shift = Math.max(0, u.bitLength() - 62);
        return Math.log(u.shiftRight(shift).doubleValue()) / Math.log(2) + shift -
            v.scale() * (Math.log(10) / Math.log(2));
    }

    /**
     * Use the {@link TailModel} to find the number of forward sum terms N required so
     * that an Euler-Maclaurin tail of at most M terms has a term that does not change
     * the result at relative precision 2^-b.
     *
     * <p>All quantities are logarithms (including log zeta from the model), so no value
     * can underflow and the model applies to any domain. The domain is defined for each s by a range of the target function
     * {@code f(s, a) = g(s) zeta(s, a)}: {@code 2^bLo <= f <= 2^bHi} (an infinite bound is
     * ignored), clipped to [minA, maxA]. Zeta is decreasing in a, so {@code bHi} gives the
     * lower limit of a. For zeta {@code g = 1}. For the polygamma function
     * {@code psi(n, x) = (-1)^(n+1) n! zeta(n+1, x)}: s = n + 1, a = x and {@code g = (s-1)!}.
     *
     * <p>M is the maximum number of significant tail terms. The implementations (production
     * and the {@link Context} implementations) stop at the first term that cannot change
     * the result and omit it, so that term may be term M + 1.
     *
     * <p>The a range is enumerated uniformly in log(a) for each s. The smallest real n
     * where the tail converges at x = a + n is found for each (s, a); the implementation
     * requires the integer N = ceil(n). Reports the parameters for the test with the
     * maximum N, and the real n and s where it occurs. Writes the maximum n per s to
     * {@code target/tail_model_<name>.csv}.
     *
     * @param name the name of the test case
     * @param psi true to use the polygamma target function
     * @param minS the minimum s
     * @param maxS the maximum s
     * @param sCount the number of s (uniform in the bits of s); 0 to enumerate integers
     * @param bHi the log2 of the upper bound on f
     * @param bLo the log2 of the lower bound on f
     * @param minA the minimum a
     * @param maxA the maximum a
     * @param aCount the number of a for each s
     * @param m the maximum number of significant tail terms M
     * @param b the relative precision 2^-b
     * @param expectedN the expected maximum N (integer)
     */
    @ParameterizedTest
    @CsvSource({
        // M is the maximum number of significant tail terms; the term that stops the tail
        // cannot change the result and is omitted (it may be term M + 1).
        // The comment is the maximum real n (the implementation requires N = ceil(n)) and its s.

        // Validation against testTailConvergence (same domain: real s, a in [25, 130],
        // zeta scaled by 2^106 is non-zero). Its tail of m terms includes the stopping term:
        // model M = m - 1. It reports real n: m=15 b=53 5.92; m=26 b=53 5.76; m=15 b=55 6.19;
        // m=18 b=63 7.02; m=26 b=106 12.37. Integer N agrees except m=18 b=63 (N=8): an
        // artefact. Its double tail terms use pow(x, -(1+s)) ~ 2^-1075 which rounds up to
        // MIN_VALUE before scaling (s=192.77, a=39.75: exact ratio at n=6.9 is 0.91).
        // The model's real n is 0.07-0.14 lower on all rows (worst cases have sub-normal terms).
        "val_m14_b53, false, 1.0001, 400, 2000, Infinity, -1180, 25, 130, 400, 14, 53, 6", // n=5.78 s=217.25
        "val_m25_b53, false, 1.0001, 400, 2000, Infinity, -1180, 25, 130, 400, 25, 53, 6", // n=5.65 s=227.67
        "val_m14_b55, false, 1.0001, 400, 2000, Infinity, -1180, 25, 130, 400, 14, 55, 7", // n=6.06 s=215.06
        "val_m17_b63, false, 1.0001, 400, 2000, Infinity, -1180, 25, 130, 400, 17, 63, 7", // n=6.89 s=217.80
        "val_m25_b106, false, 1.0001, 400, 2000, Infinity, -1180, 25, 130, 400, 25, 106, 13", // n=12.30 s=208.48

        // Production: M = 16, 2^-56 on the domain below the 2^-1075 contour
        // (measured exit k = 7 at a in [8.4, 39.5], s in [46, 208]).
        "zeta_rs_m16_b56, false, 1.0000000000000002, 4294967296, 4000, Infinity, -1075, " +
            "4.9e-324, 1.7976931348623157e308, 400, 16, 56, 7", // n=6.04 s=205.04

        // Double-double: integer s on the domain between the 2^108 and 2^-1075 contours
        // (BD_DOUBLE_DOUBLE tuning).
        "zeta_is_m26_b106, false, 2, 1837, 0, 108, -1075, 4.9e-324, 1.7976931348623157e308, 400, 26, 106, 13", // n=12.12 s=196
        "zeta_is_m30_b106, false, 2, 1837, 0, 108, -1075, 4.9e-324, 1.7976931348623157e308, 400, 30, 106, 12", // n=11.66 s=203
        "zeta_is_m30_b110, false, 2, 1837, 0, 108, -1075, 4.9e-324, 1.7976931348623157e308, 400, 30, 110, 13", // n=12.21 s=201
        "zeta_is_m53_b110, false, 2, 1837, 0, 108, -1075, 4.9e-324, 1.7976931348623157e308, 400, 53, 110, 12", // n=11.93 s=212

        // Polygamma psi(n, x), n = s - 1, on the domain 2^-1075 <= |psi| <= 2^1024.
        // The band is near x ~ n/e for large n. N is bounded and falls for large n.
        "psi_rs_m16_b56, true, 2, 1048576, 2000, 1024, -1075, 4.9e-324, 1.7976931348623157e308, 400, 16, 56, 7", // n=6.05 s=1019.65
        "psi_rs_m30_b106, true, 2, 1048576, 2000, 1024, -1075, 4.9e-324, 1.7976931348623157e308, 400, 30, 106, 12", // n=11.68 s=1093.15
    })
    @Disabled("Used to study the tail convergence")
    void testTailConvergenceModel(String name, boolean psi, double minS, double maxS, int sCount,
            double bHi, double bLo, double minA, double maxA, int aCount, int m, int b,
            int expectedN) throws IOException {
        final double ln2 = Math.log(2);
        final double logEps = -b * ln2;
        final int maxN = 1 << 16;
        final DoubleSupplier nextS;
        final int count;
        if (sCount == 0) {
            final double[] next = {Math.ceil(minS)};
            count = (int) (Math.floor(maxS) - next[0] + 1);
            nextS = () -> next[0]++;
        } else {
            count = sCount;
            nextS = createRange(sCount, minS, maxS, false);
        }
        // Overall maximum: s, a, n, log2 zeta
        double[] max = {0, 0, -1, 0};
        try (PrintStream out = getPrintStream("tail_model_" + name + ".csv")) {
            out.printf("# psi=%b s=[%s, %s] count=%d f in [2^%s, 2^%s] a in [%s, %s] aCount=%d M=%d b=%d%n",
                psi, minS, maxS, sCount, bLo, bHi, minA, maxA, aCount, m, b);
            out.println("s,a_lo,a_hi,x_star,n,a,log2_zeta");
            for (int i = 0; i < count; i++) {
                final double s = nextS.getAsDouble();
                final TailModel model = new TailModel(s, m);
                final double logG = psi ? LogGamma.value(s) : 0;
                double aLo = Double.isInfinite(bHi) ? minA : Math.max(minA, model.solveA(bHi * ln2 - logG));
                double aHi = Double.isInfinite(bLo) ? maxA : Math.min(maxA, model.solveA(bLo * ln2 - logG));
                if (aLo > aHi) {
                    // Empty domain
                    continue;
                }
                // Enumerate log(a)
                final double la = Math.log(aLo);
                final double lb = Math.log(aHi);
                final int na = aLo == aHi ? 1 : aCount;
                // Maximum for this s: a, n, log zeta
                double[] row = {0, -1, 0};
                for (int j = 0; j < na; j++) {
                    final double a = j == 0 ? aLo :
                        j == na - 1 ? aHi : Math.exp(la + (lb - la) * j / (na - 1));
                    final double lz = model.logZeta(a);
                    final int n = model.minN(a, lz, logEps, maxN);
                    Assertions.assertTrue(n >= 0, () -> String.format("No convergence: s=%s, a=%s", s, a));
                    // Real n is in (n-1, n]: only refine if it can exceed the maximum
                    if (n > row[1]) {
                        final double rn = model.realN(a, lz, logEps, n);
                        if (rn > row[1]) {
                            row = new double[] {a, rn, lz};
                        }
                    }
                }
                final double z = row[2] / ln2;
                out.printf("%s,%s,%s,%s,%.6f,%s,%.6g%n", s, aLo, aHi, model.xStar(logEps),
                    row[1], row[0], z);
                if (row[1] > max[2]) {
                    max = new double[] {s, row[0], row[1], z};
                }
            }
        }
        // The implementation requires an integer N
        final int n = (int) Math.ceil(max[2]);
        report("\"%s, %b, %s, %s, %d, %s, %s, %s, %s, %d, %d, %d, %d\", // n=%.2f s=%s%n",
            name, psi, minS, maxS, sCount, bHi, bLo, minA, maxA, aCount, m, b, n, max[2], max[0]);
        // The implementations stop at the first tail term that cannot change the result
        // and omit it. M is the maximum number of significant tail terms (the stopping
        // term may be term M + 1). Assert the N required for a tail of at most M
        // significant terms.
        Assertions.assertEquals(expectedN, n, name);
    }

    /**
     * Assert that the tail fails to converge. This uses failure cases accrued during testing.
     * It ensures that cases that failed the test implementation can be reviewed if
     * the implementation changes.
     */
    @ParameterizedTest
    @MethodSource
    void testFailedTailConvergence(double s, double a, int n, int m) {
        // Evaluate zeta with large N and support for sub-normal terms.
        // The purpose of this test is to examine if the tail can converge with
        // a much smaller N. Accuracy when using small N is evaluated elsewhere.
        final Context context = Context.DOUBLE_REF;
        final double z = zeta(s, a, context);
        final double[] t = getScaledTailTerms(m, a + n, s);
        // Convergence epsilon is 2^-53, tail terms are scaled 2^106.
        final double stop = z * 0x1p53;
        Assertions.assertFalse(canConverge(t, stop), () -> String.format(
            "Unexpected tail convergence: zeta(%s, %s) %s n=%d, m=%d. Tail = 2^-106 * %s",
                s, a, z, n, m, Arrays.toString(t)));
    }

    static Stream<Arguments> testFailedTailConvergence() {
        return Stream.of(
            Arguments.of(30.784011044176562, 7.205411373936762, 6, 13),
            Arguments.of(3.326653306613046, 1.0, 6, 12),
            Arguments.of(4.0, 1.0, 6, 12),
            Arguments.of(16.0, 2.2244488977955688, 7, 7),
            Arguments.of(16.0, 4.777555110220352, 7, 10),
            Arguments.of(64.0, 18.43687374749453, 7, 10),
            Arguments.of(5.977311652199914, 3.3806723392907463, 7, 9),
            Arguments.of(2.910160291044077, 1.1639528045623206, 7, 9),
            Arguments.of(10.784409764595118, 3.442693930852058, 8, 8),
            Arguments.of(1.4490282054459427, 1.048502805426968, 8, 8),
            Arguments.of(2.929848286313245, 1.1163961491886014, 9, 7),
            Arguments.of(2.1123819632831826, 1.2045804557520403, 9, 7)
        );
    }

    /**
     * Test the cancellation for negative half-integer a using {@code a = 0.5 - 2^b}.
     */
    @ParameterizedTest
    @CsvSource({
        "3, 9, 30",
        "21, 21, 30",
    })
    @Disabled("Used to show cancellation at half-integer a")
    void testCancellation(int ls, int us, int maxB) {
        Assertions.assertTrue(ls >= 3);
        Assertions.assertTrue(us >= ls);
        Assertions.assertTrue(maxB >= 0);
        int maxCancellation = 0;
        for (int s = ls; s <= us; s += 2) {
            for (int b = 0; b <= maxB; b++) {
                final double a = 0.5 - Math.scalb(1.0, b);
                // Cancellation: max(exponent(a), exponent(b)) - exponent(a - b)
                // We know the largest term is the zeta evaluation at 0.5
                final double z = HurwitzZetaTest.zeta(s, 0.5, Context.DOUBLE);
                final double r = HurwitzZetaTest.zeta(s, 1 - a, Context.DOUBLE);
                final int cancellation = Math.getExponent(z) - Math.getExponent(r);
                maxCancellation = Math.max(maxCancellation, cancellation);
                report("|%d|%s|%.4g|%.4g|%d|%n", s, a, z, r, cancellation);
            }
        }
        Assertions.assertTrue(maxCancellation > 53);
    }

    /**
     * Create test data at the roots of the zeta function for {@code a < 0} and odd {@code s}.
     *
     * <p>Between the poles at {@code -(t+1)} and {@code -t} (integer {@code t >= 0}) zeta
     * falls from +inf to -inf, so each interval has one root. For each root the double closest
     * to the root and its two neighbours are recorded as (s, a) for independent evaluation if
     * the cancellation of the positive and negative terms is at least 45 bits for any of the
     * three. A root at a half-integer is recorded by the same rule using its neighbours.
     *
     * <p>Cancellation (bits) of the positive sum x and negative sum y is
     * {@code max(exponent(x), exponent(y)) - exponent(x + y)}. The maximum found is 55 bits.
     * It trends down as s and |a| increase as ulp(a) limits how close a double can be to the
     * root. With 55 bits of cancellation a double-double evaluation (106 bits) retains ~51 bits:
     * a relative error up to 2^-51 (2 to 4 ulp), assuming exact double-double arguments.
     *
     * @param ls Lower bound for s (odd, {@code >= 3}).
     * @param us Upper bound for s.
     * @param minb Lower band: the pole intervals with {@code t in [2^(b-1), 2^b)}
     * ({@code t = 0} for {@code b = 0}).
     * @param maxb Upper band.
     */
    @ParameterizedTest
    @CsvSource({
        // Notes on cancellation in the computation of sum_(n=0)^infty (a+n)^-s
        // when a < 0 and s is odd.
        //
        // Sides of the computation (i.e. positive and negative sums)
        //   x = a - ceil(a) : x in (-1, 0)
        //   zeta(s, x + 1) - [ zeta(s, -x) - zeta(s, 1 - a) ]
        //
        // The most significant terms on each side are: -1 < x < 0 < 1 + x < 1.
        // At x = -0.5 these are equal and the positive side is larger as its series is
        // infinite; the root has x in (-0.5, 0) where the negative term is larger.
        //
        // As s increases the terms (0, 1)^-s dominate and the root x -> -0.5. For large s the
        // two terms (0.5 +/- ulp)^-s dominate. With the smallest ulp (x = -0.5 + 2^-54)
        // their difference is ~s * 2^(s-52), which overflows for s >= 1067.
        //
        // Half-integer roots: the true root is never at a half-integer (zeta there is
        // zeta(s, 1 - a) > 0). Near a = -(n + 0.5) the root is offset by
        //   delta(n) ~ zeta(s, n + 1.5) / |C'|, |C'| = s * 2^(s+2) * (1 - 2^-(s+1)) * zeta(s+1)
        // (the slope of the sum over all n of (u + n)^-s at u = 0.5). If delta(n) < ulp(a)/2
        // the closest double is the half-integer. Non-trivial roots therefore end at |a| ~:
        //   s  limit      code detection (sufficient condition, conservative)
        //   3  37,562     2^46
        //   5  341        2^41
        //   7  47.5       2^38
        //   9  16         2^34
        //   11 7.7        2^31
        //   13 4.2        2^27
        //   15 2.7        2^24
        //   17 1.9        2^20
        //   19 1.3        2^17
        //   21+ < 1       2^14 .. 2^0 (s = 31)
        // The code detects half-integer roots when a single negative term (0.5 - ulp)^-s
        // is larger than the whole positive side zeta(s, 0.5 + ulp); roots are then not
        // searched. With the rows below the search is complete for non-trivial roots with
        // cancellation >= 45 bits: s >= 5 is searched beyond its limit; for s = 3 the last
        // such root is at |a| ~ 26,560 and none exist in [2^15, 37,562] (the delta(n) model
        // predicted exactly the roots found for b = 12 to 15).
        //
        // Evaluation: the output records (s, a) and the value from this implementation.
        // The independent values should change sign across each recorded root.
        // Note: mpmath zeta(s, a) is unreliable for a < 0 (wrong values below a precision
        // of ~2|a|/3 digits); use hzeta.py which evaluates zeta at positive arguments only.

        // Max cancellation 55-bits
        "3, 21, 0, 6",
        // Max cancellation 52-bits
        "23, 1067, 0, 6",
        // Max cancellation 52-bits
        "3, 25, 7, 11",
        // Max cancellation 51-bits
        "3, 21, 12, 14",
        // Max cancellation 50-bits. s = 3 only (s >= 5 has no non-trivial roots)
        "3, 3, 15, 15",
    })
    @Disabled("Used to generate test data")
    void testDataZetaRoots(int ls, int us, int minb, int maxb) throws IOException {
        // Validate arguments
        Assertions.assertTrue(ls > 2, "s must be >= 3");
        Assertions.assertTrue(minb >= 0, "2^b must be >= 1");
        Assertions.assertTrue(maxb <= 51, "max a is too large as ulp(2^b - 0.5) >= 0.5");
        Assertions.assertEquals(1, ls & 1, "s must be odd");
        // Context for final evaluation around the root
        // quad-double precision should be able to evaluate to a double-double result
        // Changing this to DOUBLE_DOUBLE speeds up the test by a factor of 0.6.
        Context context;
        context = Context.BD_QUAD_DOUBLE;
        // context = Context.BD_DOUBLE_DOUBLE;
        // Maximum cancellation
        double maxc = 0;
        boolean nonHalfIntegerRoot = false;
        // Cases to record
        final ArrayList<String> cases = new ArrayList<>();
        // Threshold to include the case in the results
        final double threshold = 45;
        // Used to store information about the maximum a for all s
        final double[] roots = new double[us + 2];
        final double[] cancellation = new double[us + 2];
        // Lowest tolerance allowed
        final BrentSolver solver = new BrentSolver(0, 0, 0);
        // Search the pole intervals (-(t+1), -t) for t in [2^(b-1), 2^b) (t = 0 when b = 0).
        // Each increment in b increases the ulp which eventually forces all roots to be half-integer.
        int upperS = us;
        long time = System.nanoTime();
        for (int b = minb; b <= maxb; b++) {
            if (upperS < ls) {
                // Done
                break;
            }
            final double ua = Math.scalb(1.0, b);
            final double la = ua > 1 ? ua * 0.5 : 0;
            // ulp at the top of the band. For b = 0 this is larger than ulp(a) for |a| < 0.5,
            // so half-integer detection may be early; the sign change assertion would fail.
            final double ulp = Math.ulp(ua - 0.5);
            // Iterate s
            for (int s = ls; s <= upperS; s += 2) {
                boolean halfIntegerRoots = roots[s] > 0;
                if (!halfIntegerRoots) {
                    // If -0.5+ulp is so small that s creates a term larger than the entire
                    // positive side (zeta(s, 0.5+ulp)) then eliminate larger s and a.
                    final BigDecimal t1 = zeta(s, new BigDecimal(0.5 + ulp), null, context);
                    final BigDecimal t2 = new BigDecimal(0.5 - ulp).pow(-s, context.getMathContext());
                    if (t2.compareTo(t1) >= 0) {
                        // Any a at this ulp or larger is eliminated for this s.
                        // Set a flag for half integer roots to skip the root finder.
                        // The root will still be tested using the cancellation and included
                        // if above threshold.
                        roots[s] = b + 1;
                        halfIntegerRoots = true;
                    }
                }
                final int ss = s;
                // Assume the function is optimised for accuracy
                final DoubleUnaryOperator f = x -> HurwitzZetaTest.zetaNegativeRoot(ss, x);
                // Check if any cases were recorded
                final int casesCount = cases.size();
                for (double ta = la; ta < ua; ta += 1) {
                    // test a is integer: bracket -(a, a+1)
                    // The root should always have a - Math.ceil(a) >= -0.5.
                    // The half-integer point is a good first approximation.
                    // Setting mid as the next value will short circuit the root finding
                    // when a is large and the root is at half-integer.
                    double xx;
                    final double min = -ta - 0.5;
                    if (halfIntegerRoots) {
                        // The assertion below will verify this is the root
                        xx = min;
                    } else {
                        final double mid = Math.nextUp(min);
                        final double max = Math.nextDown(-ta);
                        xx = solver.findRoot(f, min, mid, max);
                    }
                    // Check the solver found a bracket
                    final double x0 = Math.nextDown(xx);
                    final double x1 = Math.nextUp(xx);
                    final double f0 = f.applyAsDouble(x0);
                    final double fx = f.applyAsDouble(xx);
                    final double f1 = f.applyAsDouble(x1);
                    // Root should be bracketed by a sign change, and be the minimum
                    Assertions.assertTrue(f0 > 0 && f1 < 0,
                        () -> String.format("No sign change: %d %s %s %s %s%n", ss, xx, f0, fx, f1));
                    Assertions.assertTrue(Math.abs(fx) < Math.min(f0, -f1),
                        () -> String.format("Not the minimum: %d %s %s %s %s%n", ss, xx, f0, fx, f1));
                    nonHalfIntegerRoot |= xx - Math.ceil(xx) != -0.5;
                    // Compute the cancellation using sides of the computation:
                    // x = a - ceil(a) : x in -(1, 0)
                    // zeta(s, x + 1) +/- [ zeta(s, -x) - zeta(s, 1 - a) ]
                    // Cancellation is the power of 2 magnitude difference.
                    final double[] args = {x0, xx, x1};
                    final double[] results = {f0, fx, f1};
                    // Record the root (if not half-integer) and both sides.
                    // Only do this when cancellation of is above the threshold for 1 of the results.
                    final ArrayList<String> record = new ArrayList<>();
                    double casec = 0;
                    for (int i = 0; i < 3; i++) {
                        final double a = args[i];
                        final double x = a - Math.ceil(a);
                        if (x == -0.5 || !Double.isFinite(results[i])) {
                            // Skip computing cancellation.
                            // Include the case so it can be evaluated for test resource data.
                            record.add(String.format("%s, %s%n", s, a));
                            continue;
                        }
                        // Get the terms that cancel
                        final BigDecimal z1 = zeta(s, BigDecimal.ONE.add(new BigDecimal(x)), null, context);
                        final BigDecimal z2 = negativeSeriesSum(a, x, s, context);
                        // Verify the terms are correct
                        TestUtils.assertEquals(results[i],
                            z1.add(z2, context.getMathContext()).doubleValue(), 0, null,
                            () -> String.format("%d %s %s", ss, a, z1.doubleValue()));
                        // Cancellation is the number of matching leading bits:
                        // r = x - y
                        // max(exponent(x), exponent(y)) - exponent(r)
                        final BigDecimal zz = z1.compareTo(z2.abs()) > 0 ? z1 : z2.abs();
                        final double z = zz.doubleValue();
                        double lz;
                        if (Double.isFinite(z)) {
                            lz = Math.getExponent(z);
                        } else {
                            // floor(log2(max(|x|, |y|))) - floor(log2(r)) ~ log2(max(|x|, |y|) / r)
                            // log2(z) == log10(z) / log10(2)
                            // precision - scale = floor(log10(z))
                            // The floor operation is before conversion to base 2 so is approximate
                            lz = (zz.precision() - zz.scale()) / Math.log10(2);
                        }
                        // If result is 0 the exponent is -1023. The cancellation is total and
                        // computed as the number of binary digits in z with trailing zeros.
                        final double lr = Math.getExponent(results[i]);
                        final double cx = lz - lr;
                        casec = Math.max(casec, cx);
                        maxc = Math.max(maxc, cx);
                        // Record the case
                        record.add(String.format("# %s : %s  %s%n%s, %s%n",
                            zz.round(new MathContext(4)).toEngineeringString(), shortFormat(cx),
                            results[i], s, a));
                    }
                    // Only include if at least one is above threshold
                    if (casec >= threshold) {
                        cases.addAll(record);
                        // Store largest a for this s
                        roots[s + 1] = xx;
                        // Record max cancellation for s
                        if (casec >= cancellation[s]) {
                            cancellation[s] = casec;
                            cancellation[s + 1] = xx;
                        }
                    }
                }
                if (casesCount == cases.size() && halfIntegerRoots) {
                    // No cases recorded for this s.
                    // If half-integer roots have been detected, no larger a
                    // will have non-half-integer roots since cancellation of the 0.5+/-ulp
                    // sides will reduce at higher ulp.
                    upperS = s - 2;
                    // For this ulp no higher s will have more cancellation
                    break;
                }
            }
        }
        time = System.nanoTime() - time;
        final String msg = String.format("max cancellation %s; non-half-integer root=%s", shortFormat(maxc), nonHalfIntegerRoot);
        Assertions.assertFalse(cases.isEmpty(), () -> "No test cases recorded: " + msg);
        Assertions.assertTrue(nonHalfIntegerRoot);
        Assertions.assertTrue(maxc <= 55, "Exceeded 55 bits: " + msg);

        try (PrintStream out = getPrintStream(
            String.format("hzeta_root_s%d_%d_na2b%d_2b%d.txt", ls, us, minb, maxb))) {
            final String la = minb > 0 ? "2^" + (minb - 1) : "0";
            out.printf("# s in [%d, %d] : a in [%s, 2^%d]%n", ls, us, la, maxb);
            out.printf("# Runtime: %.3fs%n", time * 1e-9);
            out.printf("# Cancellation of terms (x - y) computed using:%n");
            out.printf("# max(exponent(x), exponent(y)) - exponent(x - y)%n");
            out.printf("# Cancellation threshold = %s%n", shortFormat(threshold));
            out.printf("# Maximum cancellation (a - ceil(a) != -0.5) = %s%n", shortFormat(maxc));
            out.printf("# N = %d%n", cases.size());
            // Record detection of half-integer-roots
            boolean header = false;
            for (int s = 3; s < roots.length; s += 2) {
                if (roots[s] > 0) {
                    if (!header) {
                        header = true;
                        out.printf("# Half-integer roots:%n");
                        out.printf("# s max(|a|)%n");
                    }
                    out.printf("# %d 2^%d%n", s, (int) roots[s] - 1);
                    if (roots[s] == 1) {
                        out.printf("# [%d, %d] 2^0%n", s + 2, us);
                        break;
                    }
                }
            }
            // Summarise cases min a for all s
            out.printf("# Cases above threshold:%n");
            out.printf("# s min(a) : max_cancellation a%n");
            for (int s = 3; s < roots.length; s += 2) {
                if (roots[s + 1] < 0) {
                    out.printf("# %d %s : %s %s%n", s, roots[s + 1],
                        shortFormat(cancellation[s]), cancellation[s + 1]);
                }
            }
            out.printf("# Comment shows max(|x|, |y|), cancellation bits and computed value of zeta%n");
            cases.forEach(out::print);
        }
    }

    /**
     * Create test data for {@code a < 0} and integer {@code s} with a spread of cancellation
     * (odd {@code s}) or balance of the two sides (even {@code s}).
     *
     * <p>The value is {@code zeta(s, a) = P + (-1)^s N} with {@code x = a - ceil(a)},
     * {@code P = zeta(s, 1+x)} and {@code N = zeta(s, -x) - zeta(s, 1-a)} (both positive).
     * {@code |a|} is drawn uniform in its bits in {@code [minA, maxA)}; this selects the pole
     * interval {@code (-(n+1), -n)} with {@code n = floor(|a|)} and the half-integer
     * {@code h = -(n + 1/2)}. No root files are needed:
     *
     * <ul>
     * <li>Odd s: the root of the interval is at {@code r = h + delta} with
     * {@code delta = zeta(s, n + 3/2) / |C'|},
     * {@code |C'| = s 2^(s+2) (1 - 2^-(s+1)) zeta(s+1) = 4 s' S},
     * {@code S = (2^s - 1) zeta(s)}, {@code s' = s zeta(s+1) / zeta(s)}. The cancellation
     * (bits) at distance {@code d} from the root is modelled as {@code c ~ -log2(4 s' d)};
     * the closest double is within {@code ulp(h)/2} of the root, so the maximum is
     * {@code cmax = -log2(2 s' ulp(h))}. A target c is drawn uniform in {@code [cmin, cmax]}
     * and {@code a = r +/- 2^-c / (4 s')} (random direction), with {@code r} refined by a root
     * finder for a non-half-integer root (the linear model can be in error by more than
     * {@code ulp(h)} for small s and |a|). The actual cancellation
     * {@code max(exponent(P), exponent(N)) - exponent(P - N)} is computed in BigDecimal (the
     * root finder metric of {@link #testDataZetaRoots(int, int, int, int)}). Root type: the
     * root is at the half-integer (as a double) if {@code delta < ulp(h)/2}.
     * <li>Even s: no cancellation. The balance {@code rho = log2(P/N)} is drawn uniform in
     * {@code [-rhoMax, rhoMax]} and {@code a} solved by bisection on the bits of {@code a}
     * ({@code rho} decreases with {@code a}) using double precision zeta values.
     * </ul>
     *
     * <p>Density ({@link NegativeDensity}): {@code A} draws {@code |a|} first (uniform in its
     * bits in {@code [minA, maxA)}) and then the target (above): the cancellation falls with
     * {@code |a|} (cmax falls one bit per binade) so high cancellation is concentrated at
     * small {@code |a|}. {@code C} draws the target first, then {@code |a|} where it is
     * reachable:
     *
     * <ul>
     * <li>Odd s: c uniform in {@code [cmin, cmax(s, minA)]}, then {@code |a|} uniform in its
     * bits in {@code [minA, A(s, c))}, with {@code A(s, c)} the end of the last binade of
     * {@code |h|} where {@code cmax >= c}. The cancellation is uniform for each s.
     * <li>Even s: one ulp of {@code a} near {@code h} changes rho by
     * {@code 4 s' ulp(h) / ln 2}; {@code |a|} is limited to the binades where this is at most
     * {@code 2^-rhoBits} (at larger {@code |a|} only a few rho values near {@code h} are
     * representable).
     * </ul>
     *
     * <p>s is uniform over {@code ls + k step} or log-uniform (each allowed s with weight
     * {@code log((s+1)/s)}). An s whose target cannot be reached for any {@code |a| >= minA}
     * (odd s: {@code cmax(s, minA) <= cmin}; even s with density {@code C}: no {@code |a|}
     * above {@code minA} with the rho resolution) is excluded before sampling and listed in
     * the header. The fixture fails if no s is reachable.
     *
     * <p>Output is split by kind: odd s with a non-half-integer root ({@code root}), odd s
     * with a half-integer root ({@code half}) and even s ({@code even}). Each row has a
     * comment with the actual and modelled cancellation (odd) or rho (even).
     * The standard output summarises the actual cancellation and the share of evaluations
     * by the hybrid implementation (leading DD terms, T = 0.25) that use the DD fallback.
     *
     * @param ls Lower bound for s ({@code >= 2}).
     * @param us Upper bound for s.
     * @param step Step for s (1 or 2).
     * @param minA Lower bound for |a| ({@code >= 0.5}).
     * @param maxA Upper bound for |a| (exclusive; {@code <= 2^52}).
     * @param cmin Minimum target cancellation (bits; {@code >= 0}).
     * @param samples Number of samples.
     * @param rhoMax Limit for rho (even s).
     * @param density Order of the draws.
     * @param logUniformS Set to true for log-uniform s.
     * @param rhoBits Resolution of rho for {@link NegativeDensity#C} (even s).
     */
    @ParameterizedTest
    @CsvSource({
        "3, 21, 2, 0.5, 65536, 0, 4000, 2, A, false, 0",
        "23, 1067, 2, 0.5, 65536, 0, 2000, 2, A, false, 0",
        "2, 64, 2, 0.5, 65536, 0, 2000, 2, A, false, 0",
        // Uniform cancellation (odd s) and rho with |a| limited by its resolution (even s)
        "3, 21, 2, 0.5, 0x1.0p52, 0, 4000, 2, C, false, 4",
        "23, 1067, 2, 0.5, 0x1.0p52, 0, 2000, 2, C, true, 4",
        "2, 1020, 2, 0.5, 0x1.0p52, 0, 2000, 2, C, true, 4",
    })
    @Disabled("Used to generate test data")
    void testDataNegativeCancellation(int ls, int us, int step, double minA, double maxA,
                                      double cmin, int samples, double rhoMax,
                                      NegativeDensity density, boolean logUniformS, int rhoBits) throws IOException {
        Assertions.assertTrue(ls >= 2, "s must be >= 2");
        Assertions.assertTrue(us >= ls);
        Assertions.assertTrue(step == 1 || step == 2);
        Assertions.assertTrue(minA >= 0.5);
        Assertions.assertTrue(maxA > minA);
        Assertions.assertTrue(maxA <= 0x1.0p52, "|a| must be < 2^52 (all larger doubles are integer)");
        Assertions.assertTrue(cmin >= 0);
        Assertions.assertTrue(samples > 0);
        Assertions.assertTrue(density == NegativeDensity.A || rhoBits >= 0);
        final boolean targetFirst = density == NegativeDensity.C;
        final SplittableRandom rng = new SplittableRandom(SEED);
        final Context context = Context.BD_DOUBLE_DOUBLE;
        final MathContext mc = context.getMathContext();
        final NegativeContext nc = NegativeContext.HYBRID;
        final double ln2 = Math.log(2);
        final int ns = (us - ls) / step + 1;
        // |a| uniform in bits in [minA, maxA)
        final DoubleSupplier absA = createSampler(rng, minA, maxA, false);
        // Per s: model constants (computed on demand)
        final TailModel[] models = new TailModel[ns];
        // Output by kind: 0 root, 1 half, 2 even
        final String[] kinds = {"root", "half", "even"};
        @SuppressWarnings("unchecked")
        final ArrayList<String>[] rows = new ArrayList[] {new ArrayList<>(), new ArrayList<>(), new ArrayList<>()};
        // Summary: 5-bit bins of the actual cancellation (odd) or 0.5 bins of rho (even)
        final int bins = 13;
        final long[][] count = new long[3][bins];
        final long[][] dd = new long[3][bins];
        final int[] exact = {0};
        final int[] noRange = {0};
        final int[] noBracket = {0};
        final BrentSolver solver = new BrentSolver(0, 0, 0);
        // Maximum actual cancellation by kind (odd s only)
        final double[] maxc = new double[2];
        final double logLo = Math.log(ls);
        final double logHi = Math.log(us + 1.0);
        final long bitsMinA = Double.doubleToRawLongBits(minA);

        // Reachable s. The limits depend only on s and the parameters:
        // odd s: the largest cancellation is at minA: cmax(s, minA) > cmin (any density);
        // even s (density C): |a| limited by the resolution of rho must include values above minA.
        // Per s constants: s' = s zeta(s+1) / zeta(s); odd s: cmax(s, minA); even s: the |a| limit.
        final double[] sprime = new double[ns];
        final double[] limit = new double[ns];
        final BitSet reachable = new BitSet(ns);
        final double ulp0 = Math.ulp(Math.floor(minA) + 0.5);
        for (int i = 0; i < ns; i++) {
            final int s = ls + step * i;
            final double sp = s * RiemannZeta.value(s + 1.0) / RiemannZeta.value(s);
            sprime[i] = sp;
            if ((s & 1) == 1) {
                limit[i] = -Math.log(2 * sp * ulp0) / ln2;
                reachable.set(i, limit[i] > cmin);
            } else if (targetFirst) {
                // One ulp of a near h changes rho by 4 s' ulp(h) / ln2 <= 2^-rhoBits
                limit[i] = negativeUpperA(-rhoBits + Math.log(ln2 / (4 * sp)) / ln2, maxA);
                reachable.set(i, limit[i] > minA);
            } else {
                reachable.set(i);
            }
        }
        final int[] reach = reachable.stream().map(i -> ls + step * i).toArray();
        final int[] excluded = IntStream.range(0, ns).filter(i -> !reachable.get(i))
            .map(i -> ls + step * i).toArray();
        Assertions.assertTrue(reach.length > 0, () -> String.format(
            "No reachable s in [%d, %d] (cmin %s, minA %s, rhoBits %d)", ls, us, cmin, minA, rhoBits));

        long time = System.nanoTime();
        int made = 0;
        while (made < samples) {
            int s;
            if (logUniformS) {
                // log-uniform over the reachable s
                do {
                    s = (int) Math.floor(Math.exp(logLo + rng.nextDouble() * (logHi - logLo)));
                } while (s < ls || s > us || (s - ls) % step != 0 || !reachable.get((s - ls) / step));
            } else {
                s = reach[rng.nextInt(reach.length)];
            }
            final boolean odd = (s & 1) == 1;
            // Target first (density C): cancellation c (odd s) and the limit on |a|
            double c = 0;
            final double absAValue;
            if (targetFirst) {
                final int si = (s - ls) / step;
                final double upper;
                if (odd) {
                    // c uniform in [cmin, cmax(s, minA)]; |a| where cmax = -log2(2 s' ulp(h)) >= c
                    c = cmin + rng.nextDouble() * (limit[si] - cmin);
                    upper = negativeUpperA(-c - Math.log(2 * sprime[si]) / ln2, maxA);
                } else {
                    upper = limit[si];
                }
                // Non-empty: c <= cmax(s, minA) (odd s); reachable s (even s)
                Assertions.assertTrue(upper > minA, "empty range for |a|");
                absAValue = Double.longBitsToDouble(bitsMinA +
                    rng.nextLong(Double.doubleToRawLongBits(upper) - bitsMinA));
            } else {
                absAValue = absA.getAsDouble();
            }
            // |a| only selects the pole interval (-(n+1), -n) and its half-integer h.
            // The sample a is placed relative to the root (odd s) or the balance point (even s).
            final double n = Math.floor(absAValue);
            final double h = -(n + 0.5);
            final String comment;
            final double a;
            final int kind;
            final int bin;
            if (odd) {
                // Odd s: zeta(s, a) = P - N. Root model about the half-integer h:
                // zeta(s, a) ~ zeta(s, n + 3/2) - |C'| (a - h), with C' the slope of
                // C_s(u) = sum_{k in Z} (u+k)^-s at u = 1/2. All in logs: 2^s overflows for
                // large s and zeta(s, n + 3/2) can underflow.
                final int si = (s - ls) / step;
                if (models[si] == null) {
                    models[si] = new TailModel(s, 30);
                }
                final double zs = RiemannZeta.value(s);
                final double zs1 = RiemannZeta.value(s + 1.0);
                // s' = s zeta(s+1) / zeta(s): |C'| = 4 s' S
                final double sp = s * zs1 / zs;
                // log |C'| = log(s) + (s+2) ln2 + log1p(-2^-(s+1)) + log zeta(s+1)
                final double logC = Math.log(s) + (s + 2) * ln2 + Math.log1p(-Math.scalb(1.0, -(s + 1))) +
                    Math.log(zs1);
                // log S = log((2^s - 1) zeta(s)): the magnitude of each side P, N near h
                final double logS = s * ln2 + Math.log1p(-Math.scalb(1.0, -s)) + Math.log(zs);
                // zeta(s, a) at h (the value 1 - a = n + 3/2 of the positive side)
                final double logZ = models[si].logZeta(n + 1.5);
                // Root offset from h: r = h + delta
                final double delta = Math.exp(logZ - logC);
                // Cancellation c ~ log2(S / |zeta|) ~ -log2(4 s' |a - r|). The closest double
                // to r is within ulp(h)/2: maximum cmax = -log2(2 s' ulp(h)).
                final double ulp = Math.ulp(h);
                final double cmax = -Math.log(2 * sp * ulp) / ln2;
                // Density C: the target is reachable by construction
                Assertions.assertTrue(!targetFirst || c <= cmax, "target cancellation not reachable");
                if (cmax <= cmin) {
                    // No cancellation range at this ulp (large s and |a|): redraw
                    noRange[0]++;
                    continue;
                }
                // Root type: the double closest to the root is h if delta < ulp/2
                kind = delta < ulp * 0.5 ? 1 : 0;
                // Root: the model is linear in u - 1/2; refine a non-half-integer root
                // (the model error can exceed ulp(h) for small s and |a|).
                double r = h + delta;
                if (kind == 0) {
                    final int ss = s;
                    // Assume the function is optimised for accuracy
                    final DoubleUnaryOperator f = y -> zetaNegativeRoot(ss, y);
                    final double upper = Math.min(h + 4 * delta, Math.nextDown(-n));
                    if (f.applyAsDouble(upper) < 0) {
                        r = solver.findRoot(f, h, Math.min(r, Math.nextDown(upper)), upper);
                    } else {
                        noBracket[0]++;
                    }
                }
                // Target cancellation c uniform in [cmin, cmax]: offset d = 2^-c / (4 s')
                // from the root in a random direction (d <= 1/(4 s') < 1/12 for cmin >= 0, so a
                // stays in the pole interval).
                if (!targetFirst) {
                    c = cmin + rng.nextDouble() * (cmax - cmin);
                }
                final double d = Math.scalb(Math.exp(-c * ln2), -2) / sp;
                a = r + (rng.nextBoolean() ? d : -d);
                // Actual cancellation of the sides P = zeta(s, 1+x) and
                // N = zeta(s, -x) - zeta(s, 1-a) (computed as the negative series sum)
                final double x = a - Math.ceil(a);
                final double cx;
                if (x == -0.5) {
                    // Exact half-integer: zeta(s, a) = zeta(s, 1-a); P and N cancel exactly
                    exact[0]++;
                    cx = (logS - logZ) / ln2;
                } else {
                    final BigDecimal p = zeta(s, BigDecimal.ONE.add(new BigDecimal(x)), null, context);
                    final BigDecimal q = negativeSeriesSum(a, x, s, context);
                    final BigDecimal z = p.add(q, mc);
                    cx = Math.max(log2(p), log2(q.abs())) - log2(z.abs());
                }
                maxc[kind] = Math.max(maxc[kind], cx);
                bin = (int) Math.min(bins - 1, Math.max(0, cx / 5));
                comment = String.format("# c %s (target %s, cmax %s)%s", shortFormat(cx), shortFormat(c),
                    shortFormat(cmax), x == -0.5 ? " half-integer" : "");
            } else {
                // Even s: zeta(s, a) = P + N (no cancellation). Target balance rho = log2(P/N)
                // uniform in [-rhoMax, rhoMax]. rho = 0 is near h (P ~ N ~ S); the straddle
                // P/N in (1/2, 2) changes the binade of the result relative to the sides.
                // rho decreases with a: it increases with v = -a in (n, n+1). Bisection on the
                // bits of v (the doubles are not evenly spaced in value near v = 0).
                final double target = (2 * rng.nextDouble() - 1) * rhoMax;
                long lo = Double.doubleToRawLongBits(n == 0 ? Double.MIN_VALUE : Math.nextUp(n));
                long hi = Double.doubleToRawLongBits(Math.nextDown(n + 1));
                while (hi - lo > 1) {
                    final long mid = (lo + hi) >>> 1;
                    if (negativeRho(s, -Double.longBitsToDouble(mid)) < target) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                // Closest of the two doubles bracketing the target. Few doubles per unit at
                // large |a| (4 at 2^50) so the actual rho may be far from the target.
                final double v0 = Double.longBitsToDouble(lo);
                final double v1 = Double.longBitsToDouble(hi);
                final double r0 = negativeRho(s, -v0);
                final double r1 = negativeRho(s, -v1);
                final double v = Math.abs(r0 - target) < Math.abs(r1 - target) ? v0 : v1;
                a = -v;
                kind = 2;
                final double rho = v == v0 ? r0 : r1;
                bin = (int) Math.min(bins - 1, Math.max(0, (rho + 3) * 2));
                comment = String.format("# rho %s (target %s)", shortFormat(rho), shortFormat(target));
            }
            if (Math.ceil(a) == a) {
                // Pole (not expected)
                continue;
            }
            made++;
            rows[kind].add(String.format("%s%n%d, %s%n", comment, s, a));
            count[kind][bin]++;
            // Reported only: does the hybrid implementation use the DD fallback
            zetaNegativeHybrid(s, a, nc);
            if (negativePath == NEG_PATH_DD) {
                dd[kind][bin]++;
            }
        }
        time = System.nanoTime() - time;

        // Summary
        final String[] binLabel = new String[bins];
        for (int i = 0; i < bins; i++) {
            binLabel[i] = String.format("[%d,%d)", 5 * i, 5 * i + 5);
        }
        for (int k = 0; k < 3; k++) {
            if (rows[k].isEmpty()) {
                continue;
            }
            final StringBuilder sb = new StringBuilder();
            for (int i = 0; i < bins; i++) {
                if (count[k][i] != 0) {
                    final String label = k == 2 ?
                        String.format("rho [%s,%s)", shortFormat(i * 0.5 - 3), shortFormat(i * 0.5 - 2.5)) :
                        "c " + binLabel[i];
                    sb.append(String.format("  %s n=%d DD=%.1f%%%n", label, count[k][i], 100.0 * dd[k][i] / count[k][i]));
                }
            }
            final String name = String.format("hzeta_negc_s%d_%d_na%s_%s%s%s_%s.txt", ls, us,
                negativeLimitFormat(minA), negativeLimitFormat(maxA), logUniformS ? "_logs" : "",
                targetFirst ? "_c" : "", kinds[k]);
            report("%s: %d rows%n%s", name, rows[k].size(), sb);
            try (PrintStream out = getPrintStream(name)) {
                out.printf("# a < 0 cancellation sample: s in [%d, %d] step %d (%s); |a| in [%s, %s)%n",
                    ls, us, step, logUniformS ? "log-uniform" : "uniform", minA, maxA);
                if (targetFirst) {
                    out.printf(k == 2 ?
                        "# Density C: |a| uniform in bits up to the binade where one ulp changes rho by <= 2^-%d%n" :
                        "# Density C: target c first, then |a| uniform in bits in [minA, A(s, c)) where cmax >= c%s%n",
                        k == 2 ? rhoBits : "");
                } else {
                    out.printf("# Density A: |a| uniform in bits, then the target%n");
                }
                if (k == 2) {
                    out.printf("# Even s: rho = log2(P/N) uniform in [-%s, %s]; P = zeta(s, 1+x), " +
                        "N = zeta(s, -x) - zeta(s, 1-a), x = a - ceil(a)%n", rhoMax, rhoMax);
                } else {
                    out.printf("# Odd s (%s root): target cancellation c uniform in [%s, cmax]; " +
                        "cmax = -log2(2 s' ulp(h)), h = -(floor(|a|) + 1/2)%n",
                        k == 0 ? "non-half-integer" : "half-integer", cmin);
                    out.printf("# Cancellation: max(exponent(P), exponent(N)) - exponent(P - N) " +
                        "(BigDecimal, %d digits); max %s%n", mc.getPrecision(), shortFormat(maxc[k]));
                }
                if (excluded.length != 0) {
                    out.printf("# Excluded s (target not reachable for |a| >= minA): %s%n",
                        formatRuns(excluded, step));
                }
                out.printf("# Seed %d; samples %d (all kinds); runtime %.3fs%n", SEED, samples, time * 1e-9);
                out.printf("# N = %d%n", count[k][0] + Arrays.stream(count[k]).skip(1).sum());
                rows[k].forEach(out::print);
            }
        }
        report("exact half-integer rows %d; excluded s %d of %d; draws with no cancellation range at |a| %d; " +
            "root not bracketed %d%n", exact[0], excluded.length, ns, noRange[0], noBracket[0]);
    }

    /**
     * Compute {@code rho = log2(P/N)} for even {@code s} and {@code a < 0} using
     * double precision zeta values: {@code P = zeta(s, 1+x)}, {@code N = zeta(s, -x) - zeta(s, 1-a)},
     * {@code x = a - ceil(a)}.
     *
     * @param s Argument s (even).
     * @param a Argument a.
     * @return rho
     */
    private static double negativeRho(int s, double a) {
        final double x = a - Math.ceil(a);
        final double p = HurwitzZeta.value(s, 1 + x);
        final double n = HurwitzZeta.value(s, -x) - HurwitzZeta.value(s, 1 - a);
        return Math.log(p / n) / Math.log(2);
    }

    /**
     * Special points of the domain {@code a < 0} (integer s) used to create test data.
     */
    enum NegativeSpecial {
        /** Results near the overflow threshold. */
        OVERFLOW_EDGE,
        /** Exact half-integers with odd s: normal, sub-normal and zero results. */
        HALF_INTEGER,
        /** Exact half-integers with odd s: |a| uniform in bits. */
        HALF_INTEGER_SWEEP,
        /** Even s at half-integers and their neighbours (enumeration). */
        EVEN_HALF_INTEGER,
        /** Quarter-integers in [2^50, 2^51). */
        QUARTER_INTEGER,
        /** The doubles either side of -1/2 (closest approach to a half-integer), all s (enumeration). */
        HALF_NEIGHBOUR;
    }

    /**
     * Create test data at special points of the domain {@code a < 0} (integer {@code s}).
     *
     * <p>{@code s} is log-uniform over the reachable values in {@code [ls, us]} (each allowed s
     * with weight {@code log((s+1)/s)}); then a target {@code b = log2|zeta(s, a)|} uniform in
     * the reachable part of {@code [bLo, bHi]} for that s; then {@code a} is solved for b:
     *
     * <ul>
     * <li>{@link NegativeSpecial#OVERFLOW_EDGE} (all s): with {@code d} the distance of {@code a}
     * to the nearest integer, {@code T1 = d^-s}, {@code T2 = (1-d)^-s}, the result is
     * {@code T1 + T2} (even s) or {@code T1 - T2} (odd s) to double precision near the overflow
     * threshold (the other terms sum to less than 4). {@code d} is solved by bisection on its
     * bits (in logs). The pole is chosen with {@code |a|} uniform in bits up to the binade
     * where one ulp of {@code a} changes b by at most {@code 2^-bits}, and the side of the pole
     * at random. Even s has a minimum {@code 2^(s+1)} at {@code d = 1/2}; odd s reaches the
     * threshold next to a half-integer by cancellation when {@code s > 1023}.
     * <li>{@link NegativeSpecial#HALF_INTEGER} (odd s): at {@code a = -(n + 1/2)} the pairs
     * either side of zero cancel exactly and {@code zeta(s, a) = zeta(s, n + 3/2)}. The integer
     * {@code n} is solved by bisection ({@code |a| < 2^52}). Normal, sub-normal and zero
     * results (below 2^-1075); s above 1067 (every other {@code a} overflows) is included.
     * </ul>
     *
     * <p>Each row has a comment with the actual and target b (from the model in logs).
     * The standard output summarises the results of the hybrid implementation (infinite, zero
     * and sub-normal) and its DD fallback share.
     *
     * @param kind Kind of special point.
     * @param ls Lower bound for s.
     * @param us Upper bound for s.
     * @param bLo Lower bound for b.
     * @param bHi Upper bound for b.
     * @param bits Resolution of b for the choice of {@code |a|} (overflow edge).
     * @param samples Number of samples.
     */
    @ParameterizedTest
    @CsvSource({
        "OVERFLOW_EDGE, 2, 1067, 1020, 1025, 4, 2000",
        "HALF_INTEGER, 3, 1851, -1085, -1000, 0, 2000",
    })
    @Disabled("Used to generate test data")
    void testDataNegativeSpecial(NegativeSpecial kind, int ls, int us, double bLo, double bHi,
                                 int bits, int samples) throws IOException {
        final boolean half = kind == NegativeSpecial.HALF_INTEGER;
        Assertions.assertTrue(half || kind == NegativeSpecial.OVERFLOW_EDGE,
            "kind (other sets: testDataNegativeSpecialSet)");
        Assertions.assertTrue(ls >= 2, "s must be >= 2");
        Assertions.assertTrue(us >= ls);
        Assertions.assertTrue(!half || (ls & 1) == 1, "half-integer: odd s");
        Assertions.assertTrue(bLo < bHi);
        Assertions.assertTrue(samples > 0);
        final int step = half ? 2 : 1;
        final int ns = (us - ls) / step + 1;
        final SplittableRandom rng = new SplittableRandom(SEED);
        // Largest n with a = -(n + 1/2): |a| < 2^52 (1 - a = n + 3/2 is a double)
        final long maxN = (1L << 52) - 2;

        // Per s: reachable range of b; half-integer: range of n with b in [bLo, bHi]
        final double[] bMin = new double[ns];
        final double[] bMax = new double[ns];
        final long[][] nRange = new long[ns][];
        final TailModel[] models = new TailModel[ns];
        final BitSet reachable = new BitSet(ns);
        long pairs = 0;
        for (int i = 0; i < ns; i++) {
            final int s = ls + step * i;
            if (half) {
                final TailModel m = new TailModel(s, 30);
                models[i] = m;
                // log2 zeta(s, n + 3/2) decreases with n
                final LongToDoubleFunction fn = n -> m.logZeta(n + 1.5) / LN2;
                final long n0 = negativeFirstN(fn, bHi, maxN);
                final long n1 = negativeFirstN(fn, Math.nextDown(bLo), maxN) - 1;
                if (n0 <= n1) {
                    nRange[i] = new long[] {n0, n1};
                    bMin[i] = fn.applyAsDouble(n1);
                    bMax[i] = fn.applyAsDouble(n0);
                    pairs += n1 - n0 + 1;
                    reachable.set(i);
                }
                continue;
            } else {
                // Minimum at d = 1/2 (even s); T1 - T2 -> 0 (odd s)
                bMin[i] = Math.max(bLo, negativeLog2T(s, 0.5));
                bMax[i] = bHi;
            }
            reachable.set(i, bMin[i] < bMax[i]);
        }
        final long bandPairs = pairs;
        Assertions.assertTrue(!half || bandPairs >= samples, () -> "Too few half-integers in the band: " + bandPairs);
        final int[] excluded = IntStream.range(0, ns).filter(i -> !reachable.get(i))
            .map(i -> ls + step * i).toArray();
        Assertions.assertTrue(excluded.length < ns, () -> String.format(
            "No reachable s in [%d, %d] (b in [%s, %s])", ls, us, bLo, bHi));

        final double logLo = Math.log(ls);
        final double logHi = Math.log(us + 1.0);
        final NegativeContext nc = NegativeContext.HYBRID;
        // Rows: {s, a, b, target}
        final double[][] rows = new double[samples][];
        // Production results: infinite, zero, sub-normal; hybrid DD fallback
        final int[] counts = new int[4];
        // Unique (s, a) (a large s has few n in the band)
        final TreeSet<String> seen = new TreeSet<>();
        int duplicates = 0;
        long time = System.nanoTime();
        for (int i = 0; i < samples; i++) {
            int s;
            do {
                s = (int) Math.floor(Math.exp(logLo + rng.nextDouble() * (logHi - logLo)));
            } while (s < ls || s > us || (s - ls) % step != 0 || !reachable.get((s - ls) / step));
            final int si = (s - ls) / step;
            final double target = bMin[si] == bMax[si] ? bMin[si] :
                bMin[si] + rng.nextDouble() * (bMax[si] - bMin[si]);
            final double a;
            final double b;
            if (half) {
                final TailModel m = models[si];
                final LongToDoubleFunction fn = x -> m.logZeta(x + 1.5) / LN2;
                // Closest n in the band: first n with b <= target, or the one before
                final long[] r = nRange[si];
                final long hi = Math.min(r[1], Math.max(r[0], negativeFirstN(fn, target, maxN)));
                final long lo = Math.max(r[0], hi - 1);
                final double b0 = fn.applyAsDouble(lo);
                final double b1 = fn.applyAsDouble(hi);
                final long n = Math.abs(b0 - target) < Math.abs(b1 - target) ? lo : hi;
                a = -(n + 0.5);
                b = n == lo ? b0 : b1;
            } else {
                final int ss = s;
                // Distance d with log2 T(d) = target (decreasing in d on (0, 1/2])
                final double d = negativeSolve(Double.MIN_VALUE, 0.5, x -> negativeLog2T(ss, x), target);
                // Sensitivity of b to d; |a| limited where ulp(a) changes b by <= 2^-bits
                final double g = negativeLog2TSlope(s, d);
                final double upper = negativeUpperA(-bits - Math.log(g) / LN2, 0x1.0p52);
                // Pole interval (-(n+1), -n): |a| uniform in bits in [1, upper) selects n + 1
                final long n = upper > 1 ? (long) createSampler(rng, 1, upper, false).getAsDouble() - 1 : 0;
                final DoubleUnaryOperator fb;
                final double v;
                if (n == 0 && (upper < 1 || rng.nextBoolean())) {
                    // a = -d (pole at 0)
                    v = d;
                } else if (n == 0) {
                    // a = -(1 - d) (pole at -1)
                    fb = x -> negativeLog2T(ss, 1 - x);
                    v = negativeSolve(0.5, Math.nextDown(1.0), fb, target);
                } else if (rng.nextBoolean()) {
                    // a = -(n + d)
                    final double nn = n;
                    fb = x -> negativeLog2T(ss, x - nn);
                    v = negativeSolve(Math.nextUp(nn), nn + 0.5, fb, target);
                } else {
                    // a = -(n + 1 - d)
                    final double n1 = n + 1.0;
                    fb = x -> negativeLog2T(ss, n1 - x);
                    v = negativeSolve(n1 - 0.5, Math.nextDown(n1), fb, target);
                }
                a = -v;
                final double fl = Math.floor(v);
                b = negativeLog2T(s, Math.min(v - fl, fl + 1 - v));
            }
            if (!seen.add(s + "," + a)) {
                // Redraw
                Assertions.assertTrue(++duplicates < 100 * samples, "Too many duplicates");
                i--;
                continue;
            }
            rows[i] = new double[] {s, a, b, target};
            // Hybrid implementation: the result and its path
            final double z = zetaNegativeHybrid(s, a, nc);
            if (Double.isInfinite(z)) {
                counts[0]++;
            } else if (z == 0) {
                counts[1]++;
            } else if (Math.abs(z) < Double.MIN_NORMAL) {
                counts[2]++;
            }
            if (negativePath == NEG_PATH_DD) {
                counts[3]++;
            }
        }
        time = System.nanoTime() - time;
        Arrays.sort(rows, Comparator.comparingDouble((double[] r) -> r[0]).thenComparingDouble(r -> -r[1]));

        final String name = String.format("hzeta_negs_%s_s%d_%d_b%s_%s.txt", half ? "half" : "overflow",
            ls, us, shortFormat(bLo), shortFormat(bHi));
        report("%s: %d rows; hybrid inf %d, zero %d, sub-normal %d, DD fallback %d; excluded s %d of %d; " +
            "duplicates redrawn %d%n",
            name, samples, counts[0], counts[1], counts[2], counts[3], excluded.length, ns, duplicates);
        try (PrintStream out = getPrintStream(name)) {
            out.printf("# a < 0 special points (%s): s in [%d, %d] step %d (log-uniform); " +
                "b = log2|zeta(s, a)| target uniform in [%s, %s] (reachable part per s)%n",
                kind, ls, us, step, bLo, bHi);
            if (half) {
                out.printf("# a = -(n + 1/2): zeta(s, a) = zeta(s, n + 3/2) (odd s); n closest to the target b " +
                    "among the n with b in the band (|a| < 2^52); unique (s, a); %d pairs in the band%n", pairs);
            } else {
                out.printf("# d = distance to the nearest integer; T1 = d^-s, T2 = (1-d)^-s; b = log2(T1 +/- T2) " +
                    "(even/odd s); |a| uniform in bits up to the binade where one ulp changes b by <= 2^-%d%n", bits);
            }
            if (excluded.length != 0) {
                out.printf("# Excluded s (b not reachable): %s%n", formatRuns(excluded, step));
            }
            out.printf("# Seed %d; runtime %.3fs%n", SEED, time * 1e-9);
            out.printf("# N = %d%n", samples);
            for (final double[] r : rows) {
                out.printf("# b %s (target %s)%n%d, %s%n", shortFormat(r[2]), shortFormat(r[3]), (int) r[0], r[1]);
            }
        }
    }

    /**
     * Create test data for sets of special points of the domain {@code a < 0} (integer
     * {@code s}) that are not solved for a target result:
     *
     * <ul>
     * <li>{@link NegativeSpecial#HALF_INTEGER_SWEEP} (odd s): {@code s} log-uniform (each
     * allowed s with weight {@code log((s+1)/s)}), {@code |a|} uniform in its bits in
     * {@code [1/2, 2^52)} and {@code a = -(floor(|a|) + 1/2)}: at a half-integer the pairs either
     * side of zero cancel exactly and {@code zeta(s, a) = zeta(s, n + 3/2)}. Includes
     * {@code [2^51, 2^52)} where every non-integer double is a half-integer. Unique (s, a).
     * Draws with a model result {@code b < bMin} are rejected (most large s with large
     * {@code |a|} give a zero result): the density is that of the draw restricted to
     * {@code b >= bMin}, which shifts rows to small s and large {@code |a|}.
     * <li>{@link NegativeSpecial#EVEN_HALF_INTEGER} (even s, enumeration; samples ignored): the
     * half-integers {@code -1/2, -3/2, -5/2, -21/2, -(2^10 + 1/2), -(2^k + 1/2)} for
     * {@code k = 20, 30, 40, 50} and {@code -(2^52 - 1/2)}, and their neighbouring doubles
     * (integers excluded). The result is near {@code 2 (2^s - 1) zeta(s)} (overflow above
     * {@code s = 1022}).
     * <li>{@link NegativeSpecial#QUARTER_INTEGER} (s with a finite result at {@code d = 1/4}):
     * {@code s} log-uniform, {@code a = -(n + u)} with {@code n} uniform in {@code [2^50, 2^51)}
     * and {@code u} = 1/4 or 3/4 (in this binade a non-integer double has u = 1/4, 1/2 or 3/4).
     * Unique (s, a).
     * <li>{@link NegativeSpecial#HALF_NEIGHBOUR} (all s, enumeration; samples ignored): the doubles
     * either side of {@code -1/2}, {@code -1/2 + 2^-54} and {@code -1/2 - 2^-53}: the closest
     * approach of a double to a half-integer. Odd s: the largest cancellation a double argument
     * reaches for each s (about {@code 1.585 s} bits for s up to ~27; ~47 bits at s ~ 31 where
     * the root is within an ulp of {@code -1/2}; then a result ~{@code 2^(s-47)} of opposite sign
     * at the two points, finite to s = 1065). {@code u = a + 1} is not a double: the evaluation
     * must use the exact {@code x = a - ceil(a)}. Even s: no cancellation (the value at the
     * half-integer); s with an infinite result at {@code d = 1/2} are excluded. The row comment
     * is the cancellation {@code c} of the sides {@code P = zeta(s, 1+x)} and
     * {@code N = zeta(s, -x) - zeta(s, 1-a)}, {@code max(|P|, |N|) / |zeta|} in bits, and
     * {@code b = log2|zeta(s, a)|}, both from the root finder context (BigDecimal).
     * </ul>
     *
     * <p>Other rows have a comment with the model {@code b = log2|zeta(s, a)|}: the exact log zeta
     * for half-integers with odd s; otherwise {@code log2(T1 +/- T2)} for the two terms closest
     * to the pole (see {@link #testDataNegativeSpecial}). The standard output summarises the
     * results of the hybrid implementation (infinite, zero and sub-normal) and its DD fallback
     * share.
     *
     * @param kind Kind of special point.
     * @param ls Lower bound for s.
     * @param us Upper bound for s.
     * @param bMin Minimum model {@code log2|zeta(s, a)|} of a sampled row (an integer, in the file
     * name; -infinity to accept all; the enumerations require -infinity).
     * @param samples Number of samples (not used by the enumeration).
     */
    @ParameterizedTest
    @CsvSource({
        "HALF_INTEGER_SWEEP, 3, 1851, -1085, 2000",
        "EVEN_HALF_INTEGER, 1000, 1024, -Infinity, 0",
        "QUARTER_INTEGER, 2, 511, -Infinity, 1000",
        "HALF_NEIGHBOUR, 2, 1067, -Infinity, 0",
    })
    @Disabled("Used to generate test data")
    void testDataNegativeSpecialSet(NegativeSpecial kind, int ls, int us, double bMin, int samples)
        throws IOException {
        Assertions.assertTrue(ls >= 2, "s must be >= 2");
        Assertions.assertTrue(us >= ls);
        final boolean sweep = kind == NegativeSpecial.HALF_INTEGER_SWEEP;
        final boolean even = kind == NegativeSpecial.EVEN_HALF_INTEGER;
        final boolean quarter = kind == NegativeSpecial.QUARTER_INTEGER;
        final boolean neighbour = kind == NegativeSpecial.HALF_NEIGHBOUR;
        Assertions.assertTrue(sweep || even || quarter || neighbour, "kind");
        Assertions.assertTrue(!sweep || (ls & 1) == 1, "half-integer sweep: odd s");
        Assertions.assertTrue(!even || (ls & 1) == 0, "even s");
        Assertions.assertTrue(even || neighbour || samples > 0);
        Assertions.assertTrue(!(even || neighbour) || bMin == Double.NEGATIVE_INFINITY, "enumeration: no bMin");
        Assertions.assertTrue(bMin == Double.NEGATIVE_INFINITY || Math.rint(bMin) == bMin, "bMin: integer (file name)");
        final int step = quarter || neighbour ? 1 : 2;
        final int ns = (us - ls) / step + 1;
        final SplittableRandom rng = new SplittableRandom(SEED);

        // Reachable s: quarter-integers require a finite result at d = 1/4 and b >= bMin;
        // half-integers require b >= bMin at the largest result (n = 0: zeta(s, 3/2)).
        final TailModel[] models = new TailModel[ns];
        final BitSet reachable = new BitSet(ns);
        for (int i = 0; i < ns; i++) {
            final int s = ls + step * i;
            final boolean ok;
            if (sweep) {
                models[i] = new TailModel(s, 30);
                ok = models[i].logZeta(1.5) / LN2 >= bMin;
            } else if (quarter) {
                final double b = negativeLog2T(s, 0.25);
                ok = b <= 1025 && b >= bMin;
            } else if (neighbour) {
                // Even s: the result is near the value at d = 1/2 (minimum of the sum).
                // Odd s: finite to s = 1065 (set by us).
                ok = (s & 1) == 1 || negativeLog2T(s, 0.5) <= 1025;
            } else {
                ok = true;
            }
            reachable.set(i, ok);
        }
        final int[] excluded = IntStream.range(0, ns).filter(i -> !reachable.get(i))
            .map(i -> ls + step * i).toArray();
        Assertions.assertTrue(excluded.length < ns, () -> String.format("No reachable s in [%d, %d]", ls, us));

        final double logLo = Math.log(ls);
        final double logHi = Math.log(us + 1.0);
        // Rows: {s, a, b} or {s, a, b, c}
        final ArrayList<double[]> rows = new ArrayList<>();
        final TreeSet<String> seen = new TreeSet<>();
        int duplicates = 0;
        long rejected = 0;
        long time = System.nanoTime();
        if (neighbour) {
            final Context context = Context.ROOT;
            final MathContext mc = context.getMathContext();
            for (int s = ls; s <= us; s += step) {
                if (!reachable.get(s - ls)) {
                    continue;
                }
                for (final double a : new double[] {Math.nextUp(-0.5), Math.nextDown(-0.5)}) {
                    // x = a - ceil(a) = a (exact); 1 + x is not a double
                    final double x = a - Math.ceil(a);
                    final BigDecimal p = zeta(s, BigDecimal.ONE.add(new BigDecimal(x)), null, context);
                    final BigDecimal q = negativeSeriesSum(a, x, s, context);
                    final BigDecimal z = p.add(q, mc);
                    final double lz = log2(z.abs());
                    rows.add(new double[] {s, a, lz, Math.max(log2(p), log2(q.abs())) - lz});
                }
            }
        } else if (even) {
            final double[] h = {0.5, 1.5, 2.5, 10.5, 0x1.0p10 + 0.5, 0x1.0p20 + 0.5, 0x1.0p30 + 0.5,
                0x1.0p40 + 0.5, 0x1.0p50 + 0.5, 0x1.0p52 - 0.5};
            for (int s = ls; s <= us; s += step) {
                for (final double x : h) {
                    for (final double v : new double[] {Math.nextDown(x), x, Math.nextUp(x)}) {
                        if (Math.rint(v) != v) {
                            final double fl = Math.floor(v);
                            rows.add(new double[] {s, -v, negativeLog2T(s, Math.min(v - fl, fl + 1 - v))});
                        }
                    }
                }
            }
        } else {
            final DoubleSupplier absA = createSampler(rng, 0.5, 0x1.0p52, false);
            while (rows.size() < samples) {
                int s;
                do {
                    s = (int) Math.floor(Math.exp(logLo + rng.nextDouble() * (logHi - logLo)));
                } while (s < ls || s > us || (s - ls) % step != 0 || !reachable.get((s - ls) / step));
                final double a;
                final double b;
                if (sweep) {
                    final double n = Math.floor(absA.getAsDouble());
                    a = -(n + 0.5);
                    b = models[(s - ls) / step].logZeta(n + 1.5) / LN2;
                } else {
                    final long n = (1L << 50) + rng.nextLong(1L << 50);
                    a = -(n + (rng.nextBoolean() ? 0.25 : 0.75));
                    b = negativeLog2T(s, 0.25);
                }
                if (b < bMin) {
                    rejected++;
                    continue;
                }
                if (!seen.add(s + "," + a)) {
                    Assertions.assertTrue(++duplicates < 100 * samples, "Too many duplicates");
                    continue;
                }
                rows.add(new double[] {s, a, b});
            }
        }
        // Hybrid implementation: results and DD fallback
        final NegativeContext nc = NegativeContext.HYBRID;
        final int[] counts = new int[4];
        for (final double[] r : rows) {
            final double z = zetaNegativeHybrid((int) r[0], r[1], nc);
            if (Double.isInfinite(z)) {
                counts[0]++;
            } else if (z == 0) {
                counts[1]++;
            } else if (Math.abs(z) < Double.MIN_NORMAL) {
                counts[2]++;
            }
            if (negativePath == NEG_PATH_DD) {
                counts[3]++;
            }
        }
        time = System.nanoTime() - time;
        rows.sort(Comparator.comparingDouble((double[] r) -> r[0]).thenComparingDouble(r -> -r[1]));

        final String token = sweep ? "halfsweep" : even ? "evenhalf" : quarter ? "quarter" : "halfnb";
        final String name = String.format("hzeta_negs_%s_s%d_%d%s.txt", token, ls, us,
            bMin == Double.NEGATIVE_INFINITY ? "" : String.format("_b%d", (long) Math.ceil(bMin)));
        report("%s: %d rows; hybrid inf %d, zero %d, sub-normal %d, DD fallback %d; excluded s %d of %d; " +
            "duplicates redrawn %d; rejected b < bMin %d%n",
            name, rows.size(), counts[0], counts[1], counts[2], counts[3], excluded.length, ns, duplicates,
            rejected);
        try (PrintStream out = getPrintStream(name)) {
            if (sweep) {
                out.printf("# a < 0 special points (%s): odd s in [%d, %d] (log-uniform); |a| uniform in bits in " +
                    "[0.5, 2^52); a = -(floor(|a|) + 1/2): zeta(s, a) = zeta(s, n + 3/2); unique (s, a)%n",
                    kind, ls, us);
            } else if (even) {
                out.printf("# a < 0 special points (%s): even s in [%d, %d]; a = -1/2, -3/2, -5/2, -21/2, " +
                    "-(2^k + 1/2) (k = 10, 20, 30, 40, 50), -(2^52 - 1/2) and the neighbouring doubles " +
                    "(integers excluded)%n", kind, ls, us);
            } else if (quarter) {
                out.printf("# a < 0 special points (%s): s in [%d, %d] (log-uniform; finite at d = 1/4); " +
                    "a = -(n + u), n uniform in [2^50, 2^51), u = 1/4 or 3/4; unique (s, a)%n", kind, ls, us);
            } else {
                out.printf("# a < 0 special points (%s): s in [%d, %d]; a = -1/2 + 2^-54, -1/2 - 2^-53 " +
                    "(the doubles either side of -1/2)%n", kind, ls, us);
            }
            if (neighbour) {
                out.printf("# Row comment: c = log2(max(|P|, |N|) / |zeta|), P = zeta(s, 1+x), " +
                    "N = zeta(s, -x) - zeta(s, 1-a), x = a - ceil(a); b = log2|zeta(s, a)| (BigDecimal, " +
                    "root finder context)%n");
            } else {
                out.printf("# Model: b = log2|zeta(s, a)|: %s%n", sweep ? "log zeta(s, n + 3/2)" :
                    "log2(T1 +/- T2), T1 = d^-s, T2 = (1-d)^-s, d = distance to the nearest integer");
            }
            if (bMin != Double.NEGATIVE_INFINITY) {
                out.printf("# Rejected draws with b < %s: %d (acceptance %.4f)%n", shortFormat(bMin), rejected,
                    (double) (rows.size() + duplicates) / (rows.size() + duplicates + rejected));
            }
            if (excluded.length != 0) {
                out.printf("# Excluded s (%s): %s%n",
                    bMin == Double.NEGATIVE_INFINITY ? "not finite" : "not finite or b < bMin",
                    formatRuns(excluded, step));
            }
            out.printf("# Seed %d; runtime %.3fs%n", SEED, time * 1e-9);
            out.printf("# N = %d%n", rows.size());
            for (final double[] r : rows) {
                if (r.length == 4) {
                    out.printf("# c %s (b %s)%n%d, %s%n", shortFormat(r[3]), shortFormat(r[2]), (int) r[0], r[1]);
                } else {
                    out.printf("# b %s%n%d, %s%n", shortFormat(r[2]), (int) r[0], r[1]);
                }
            }
        }
    }

    /**
     * Compute {@code log2(T1 + T2)} (even s) or {@code log2(T1 - T2)} (odd s) with
     * {@code T1 = d^-s}, {@code T2 = (1-d)^-s} for {@code d in (0, 1/2]}: the result of zeta
     * for {@code a < 0} at distance {@code d} from the nearest integer when the other terms
     * (less than 4) are negligible. Decreasing in {@code d}.
     *
     * @param s Argument s.
     * @param d Distance to the nearest integer.
     * @return log2(T1 +/- T2)
     */
    private static double negativeLog2T(int s, double d) {
        final boolean odd = (s & 1) == 1;
        if (odd && d == 0.5) {
            return Double.NEGATIVE_INFINITY;
        }
        final double l1 = -s * Math.log(d);
        final double l2 = -s * Math.log1p(-d);
        final double l = odd ? l1 + Math.log(-Math.expm1(l2 - l1)) : l1 + Math.log1p(Math.exp(l2 - l1));
        return l / LN2;
    }

    /**
     * Find the first {@code n} in {@code [0, maxN + 1]} where the decreasing function
     * {@code f(n) <= x} ({@code maxN + 1} if none).
     *
     * @param f Function.
     * @param x Value.
     * @param maxN Maximum n.
     * @return n
     */
    private static long negativeFirstN(LongToDoubleFunction f, double x, long maxN) {
        if (f.applyAsDouble(0) <= x) {
            return 0;
        }
        if (f.applyAsDouble(maxN) > x) {
            return maxN + 1;
        }
        // f(lo) > x, f(hi) <= x
        long lo = 0;
        long hi = maxN;
        while (hi - lo > 1) {
            final long mid = (lo + hi) >>> 1;
            if (f.applyAsDouble(mid) > x) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        return hi;
    }

    /**
     * Compute the magnitude of the derivative of {@link #negativeLog2T(int, double)} with
     * respect to {@code d}: with {@code r = T2 / T1},
     * {@code |d log2 T / dd| = s (1/d -/+ r/(1-d)) / ((1 +/- r) ln 2)} (even/odd s).
     *
     * @param s Argument s.
     * @param d Distance to the nearest integer ({@code d < 1/2} for odd s).
     * @return the slope magnitude
     */
    private static double negativeLog2TSlope(int s, double d) {
        final double lr = -s * (Math.log1p(-d) - Math.log(d));
        final double r = Math.exp(lr);
        final double g = (s & 1) == 1 ?
            s * (1 / d + r / (1 - d)) / -Math.expm1(lr) :
            s * (1 / d - r / (1 - d)) / (1 + r);
        return Math.abs(g) / LN2;
    }

    /**
     * Find the double {@code x} in {@code [lo, hi]} (both positive) where the monotonic
     * function {@code f(x)} is closest to the target. Bisection on the bits of x.
     *
     * @param lo Lower bound.
     * @param hi Upper bound.
     * @param f Function.
     * @param target Target.
     * @return x
     */
    private static double negativeSolve(double lo, double hi, DoubleUnaryOperator f, double target) {
        long l = Double.doubleToRawLongBits(lo);
        long h = Double.doubleToRawLongBits(hi);
        final boolean increasing = f.applyAsDouble(hi) > f.applyAsDouble(lo);
        if (increasing ? f.applyAsDouble(lo) >= target : f.applyAsDouble(lo) <= target) {
            return lo;
        }
        if (increasing ? f.applyAsDouble(hi) <= target : f.applyAsDouble(hi) >= target) {
            return hi;
        }
        // f(l) on one side of the target, f(h) on the other
        while (h - l > 1) {
            final long mid = (l + h) >>> 1;
            final double fm = f.applyAsDouble(Double.longBitsToDouble(mid));
            if (increasing == fm < target) {
                l = mid;
            } else {
                h = mid;
            }
        }
        final double x0 = Double.longBitsToDouble(l);
        final double x1 = Double.longBitsToDouble(h);
        return Math.abs(f.applyAsDouble(x0) - target) <= Math.abs(f.applyAsDouble(x1) - target) ? x0 : x1;
    }

    /**
     * Format sorted values as runs separated by the step, e.g. {@code 3, 7-11, 15}.
     *
     * @param values Values (sorted).
     * @param step Step between consecutive values of a run.
     * @return the string
     */
    private static String formatRuns(int[] values, int step) {
        final StringBuilder sb = new StringBuilder();
        for (int i = 0; i < values.length;) {
            int j = i;
            while (j + 1 < values.length && values[j + 1] == values[j] + step) {
                j++;
            }
            if (sb.length() != 0) {
                sb.append(", ");
            }
            sb.append(values[i]);
            if (j > i) {
                sb.append('-').append(values[j]);
            }
            i = j + 1;
        }
        return sb.toString();
    }

    /**
     * Upper limit (exclusive) on {@code |a|} where the half-integer {@code h = -(floor(|a|) + 1/2)}
     * has {@code ulp(h) <= 2^e}, {@code e = floor(log2Ulp)}: {@code ulp(h) = 2^(E-52)} with
     * {@code E} the exponent of {@code |h|}, so {@code |h| < 2^(e+53)}, i.e.
     * {@code floor(|a|) + 1/2 < 2^(e+53)}, i.e. {@code |a| < 2^(e+53)} ({@code e >= -53}).
     *
     * @param log2Ulp log2 of the largest allowed ulp(h).
     * @param maxA Upper limit on |a|.
     * @return the limit (0 if no |a| has a small enough ulp(h))
     */
    private static double negativeUpperA(double log2Ulp, double maxA) {
        final int e = (int) Math.floor(log2Ulp);
        return e < -53 ? 0 : Math.min(maxA, Math.scalb(1.0, e + 53));
    }

    /**
     * Format a limit on |a| for a file name: powers of 2 from 2^20 as {@code 2pK};
     * otherwise {@link #shortFormat(double)}.
     *
     * @param x Value.
     * @return the string
     */
    private static String negativeLimitFormat(double x) {
        return x >= 0x1.0p20 && isPowerOf2(x) ? "2p" + Math.getExponent(x) : shortFormat(x);
    }

    /**
     * Order of the draws for the negative {@code a} cancellation sample data.
     */
    enum NegativeDensity {
        /** |a| first, then the target cancellation or rho. */
        A,
        /** Target cancellation first (odd s), then |a| where it is reachable; even s:
         * |a| limited by the resolution of rho. */
        C;
    }

    /**
     * Band of the distance {@code d} of {@code a < 0} to the nearest integer (pole) used
     * to sample negative {@code a} test data.
     */
    enum NegativeBand {
        /** Finite result. */
        FINITE,
        /** Finite result with more than one significant term. */
        MULTI,
        /** Finite result dominated by the term closest to the pole (single term to 2^-108). */
        SINGLE
    }

    /**
     * Create test data for {@code a < 0} and integer {@code s} uniform over the doubles
     * {@code a} where the result is finite (or a band of the finite domain).
     *
     * <p>{@code s} is log-uniform in {@code [minS, maxS]}: {@code P(s) ~ log((s+1)/s)}; an
     * {@code s} with an empty band is redrawn. Large {@code s} is mostly easy (the term
     * closest to the pole dominates), so a density uniform in {@code s} would add mostly
     * easy cases.
     *
     * <p>Let {@code d = min(u, 1-u)} with {@code u = |a| - floor(|a|)} be the distance to
     * the nearest integer. The two largest terms are {@code T1 = d^-s} and
     * {@code T2 = (1-d)^-s} (adjacent to the pole, opposite sides); all other terms sum to
     * below 4 in magnitude ({@code 2 zeta(2)}). The conditions below are monotonic in
     * {@code d}, so each holds on an interval of {@code d} bounded by a threshold that
     * depends on {@code s} (found by bisection on the bits of {@code d}):
     *
     * <ul>
     * <li>finite: {@code T1 + T2} (even s) or {@code T1 - T2} (odd s) {@code <= 2^1025}.
     * This holds for {@code d >= dF(s)}, the finite threshold. The other terms cannot change
     * a result of this size. The limit includes results in {@code (MAX_VALUE, 2^1025)} which
     * round to infinity: the overflow edge (the test tolerance measures an infinite expected
     * value below 2^1025 in ulps of {@code MAX_VALUE}). Even {@code s >= 1023} overflows
     * everywhere; odd {@code s >= 1024} is finite only within ~{@code 2^(1024-s)/s} of a half-integer.
     * <li>single term: {@code (T2 + 4) / T1 < 2^-108}. This holds for {@code d < dS(s)}, the
     * single-term threshold.
     * </ul>
     *
     * <p>The bands ({@code dF = dF(s)}, {@code dS = dS(s)}; empty for some {@code s}):
     * {@link NegativeBand#FINITE}: {@code d in [dF, 1/2]};
     * {@link NegativeBand#MULTI}: {@code d in [max(dF, dS), 1/2]};
     * {@link NegativeBand#SINGLE}: {@code d in [dF, dS)}.
     *
     * <p>{@code |a| > 1} ({@code minA >= 1}): {@code |a|} uniform in its bits in
     * {@code [minA, maxA)} and rejected outside the band. Each binade of {@code |a| >= 1}
     * holds 2^52 doubles, so this is uniform over the doubles in the band. Integers
     * (poles) have {@code d = 0} and are rejected.
     *
     * <p>{@code |a| < 1} ({@code maxA <= 1}): the band is {@code |a| in [d0, d1]} (pole 0)
     * and {@code [1 - d1, 1 - d0]} (pole -1). The coordinate {@code t(|a|)} is uniform in
     * its bits over the band: {@link Coordinate#VALUE} spreads out the pole at 0,
     * {@link Coordinate#ONE_MINUS} the pole at -1.
     *
     * <p>The header gives the estimated number of {@code (s, a)} pairs in the band (summed
     * over {@code s} with a non-empty band). Output is sorted by {@code |a|} then {@code s}.
     * The standard output summarises the hybrid implementation (infinite and zero results and
     * the DD fallback share) by binade of {@code s}.
     *
     * @param minS Lower bound for s ({@code >= 2}).
     * @param maxS Upper bound for s.
     * @param minA Lower bound for |a|.
     * @param maxA Upper bound for |a| (exclusive; {@code <= 1} or {@code <= 2^52}).
     * @param ac Coordinate for |a| ({@code |a| < 1} only).
     * @param band Band of the distance to the pole ({@code |a| > 1}: finite only).
     * @param samples Number of samples.
     */
    @ParameterizedTest
    @CsvSource({
        "2, 1023, 1, 0x1.0p52, VALUE, FINITE, 25000",
        "2, 1023, 0, 1, VALUE, MULTI, 25000",
        "2, 1023, 0, 1, ONE_MINUS, MULTI, 25000",
        "2, 1023, 0, 1, VALUE, SINGLE, 2500",
        "2, 1023, 0, 1, ONE_MINUS, SINGLE, 2500",
    })
    @Disabled("Used to generate test data")
    void testDataNegativeDomain(int minS, int maxS, double minA, double maxA, Coordinate ac,
                                NegativeBand band, int samples) throws IOException {
        Assertions.assertTrue(minS >= 2, "s must be >= 2");
        Assertions.assertTrue(maxS >= minS);
        Assertions.assertTrue(minA < maxA);
        Assertions.assertTrue(samples > 0);
        // The limits on |a| may be integers (poles of zeta). They are valid limits: the
        // sampler rejects integer a (d = 0 is outside every band).
        final boolean small = maxA <= 1;
        if (small) {
            Assertions.assertTrue(minA >= 0);
            Assertions.assertTrue(ac == Coordinate.VALUE || ac == Coordinate.ONE_MINUS);
        } else {
            Assertions.assertTrue(minA >= 1 && maxA <= 0x1.0p52, "minA >= 1, maxA <= 2^52");
            Assertions.assertTrue(isPowerOf2(minA) && isPowerOf2(maxA), "binade limits (count)");
            Assertions.assertSame(Coordinate.VALUE, ac);
            Assertions.assertSame(NegativeBand.FINITE, band);
        }
        final SplittableRandom rng = new SplittableRandom(SEED);
        // Per s: band in d (inclusive) and, for |a| < 1, the coordinate ranges of the band
        final double[][] dBand = new double[maxS + 1][];
        final long[][][] ranges = new long[maxS + 1][][];
        double total = 0;
        int empty = 0;
        for (int s = minS; s <= maxS; s++) {
            final double[] db = negativeBand(s, band);
            dBand[s] = db;
            if (db == null) {
                empty++;
                continue;
            }
            if (small) {
                final double[][] iv = negativeBandSmall(db[0], db[1], minA, maxA);
                if (iv.length == 0) {
                    dBand[s] = null;
                    empty++;
                    continue;
                }
                // Values with a coordinate that rounds outside (0, 1) are not reachable
                // (e.g. ONE_MINUS: |a| < 2^-54 has 1 - |a| = 1)
                ranges[s] = Arrays.stream(iv).map(v -> ac.range(v[0], v[1]))
                    .filter(r -> r[0] <= r[1]).toArray(long[][]::new);
                if (ranges[s].length == 0) {
                    dBand[s] = null;
                    empty++;
                    continue;
                }
                for (final double[] v : iv) {
                    total += Double.doubleToRawLongBits(v[1]) - Double.doubleToRawLongBits(v[0]) + 1;
                }
            } else {
                total += negativeBandCount(db[0], minA, maxA);
            }
        }
        Assertions.assertTrue(empty <= maxS - minS, "All bands empty");

        final double logLo = Math.log(minS);
        final double logHi = Math.log(maxS + 1.0);
        final DoubleSupplier absA = small ? null : createSampler(rng, minA, maxA, false);
        final double[][] rows = new double[samples][];
        long tries = 0;
        long time = System.nanoTime();
        for (int i = 0; i < samples; i++) {
            // log-uniform integer s; redraw if the band is empty
            int s;
            do {
                s = (int) Math.floor(Math.exp(logLo + rng.nextDouble() * (logHi - logLo)));
            } while (s < minS || s > maxS || dBand[s] == null);
            final double d0 = dBand[s][0];
            final double d1 = dBand[s][1];
            double v;
            for (;;) {
                tries++;
                Assertions.assertTrue(tries < (1L << 40), "Too many rejections");
                if (small) {
                    // Coordinate range chosen by its number of doubles
                    final long[][] r = ranges[s];
                    final long w0 = r[0][1] - r[0][0] + 1;
                    final long w = r.length == 1 ? w0 : w0 + r[1][1] - r[1][0] + 1;
                    long x = rng.nextLong(w);
                    x = x < w0 ? r[0][0] + x : r[1][0] + x - w0;
                    v = ac.toV(x);
                    if (!(v > 0 && v < 1)) {
                        continue;
                    }
                } else {
                    v = absA.getAsDouble();
                }
                // Distance to the nearest integer (exact)
                final double n = Math.floor(v);
                final double d = Math.min(v - n, n + 1 - v);
                if (d >= d0 && d <= d1) {
                    break;
                }
            }
            rows[i] = new double[] {s, -v};
        }
        time = System.nanoTime() - time;
        Arrays.sort(rows, Comparator.<double[]>comparingDouble(r -> -r[1]).thenComparingDouble(r -> r[0]));

        // Summary by binade of s: production infinite / zero results; hybrid DD fallback
        final NegativeContext nc = NegativeContext.HYBRID;
        final int bins = 11;
        final long[][] stats = new long[bins][4];
        for (final double[] r : rows) {
            final int s = (int) r[0];
            final long[] st = stats[31 - Integer.numberOfLeadingZeros(s)];
            st[0]++;
            // Hybrid implementation: the result and its path
            final double z = zetaNegativeHybrid(s, r[1], nc);
            if (Double.isInfinite(z)) {
                st[1]++;
            } else if (z == 0) {
                st[2]++;
            }
            if (negativePath == NEG_PATH_DD) {
                st[3]++;
            }
        }
        final String name = String.format("hzeta_negd_s%d_%d_na%s_%s%s_%s.txt", minS, maxS,
            nameFormat(minA), nameFormat(maxA), ac.token("a"), band.name().toLowerCase(Locale.ROOT));
        final StringBuilder sb = new StringBuilder();
        for (int b = 0; b < bins; b++) {
            final long[] st = stats[b];
            if (st[0] != 0) {
                sb.append(String.format("  s [%d,%d) n=%d inf=%d zero=%d DD=%.2f%%%n", 1 << b, 2 << b,
                    st[0], st[1], st[2], 100.0 * st[3] / st[0]));
            }
        }
        report("%s: %d rows; acceptance %.4f; s with empty band %d%n%s", name, samples,
            (double) samples / tries, empty, sb);
        try (PrintStream out = getPrintStream(name)) {
            out.printf("# a < 0 domain sample: s in [%d, %d] log-uniform (P(s) ~ log((s+1)/s)); " +
                "s with an empty band excluded (%d)%n", minS, maxS, empty);
            out.printf("# |a| in [%s, %s): uniform in bits(%s)%n", minA, maxA, ac.label("|a|"));
            out.printf("# Band %s: d = distance of a to the nearest integer, T1 = d^-s, T2 = (1-d)^-s; " +
                "finite: T1 +/- T2 <= 2^1025 (even/odd s); single term: (T2 + 4) / T1 < 2^-108%n", band);
            out.printf("# Estimated (s, a) pairs in the band: %s%n", total);
            out.printf("# Seed %d; acceptance %.4f; runtime %.3fs%n", SEED, (double) samples / tries, time * 1e-9);
            out.printf("# N = %d%n", samples);
            for (final double[] r : rows) {
                out.printf("%d, %s%n", (int) r[0], r[1]);
            }
        }
    }

    /**
     * Gets the band of the distance {@code d} to the nearest integer for {@code a < 0}.
     * See {@link #testDataNegativeDomain(int, int, double, double, Coordinate, NegativeBand, int)}.
     *
     * @param s Argument s.
     * @param band Band.
     * @return {d0, d1} (inclusive), or null if empty
     */
    private static double[] negativeBand(int s, NegativeBand band) {
        final boolean odd = (s & 1) == 1;
        // Overflow edge included: results up to 2^1025 (computed in logs)
        final double limit = 1025 * LN2;
        final double log4 = Math.log(4);
        // log of T1 and T2
        final DoublePredicate finite = d -> {
            if (odd && d == 0.5) {
                return true;
            }
            final double l1 = -s * Math.log(d);
            final double l2 = -s * Math.log1p(-d);
            final double l = odd ? l1 + Math.log(-Math.expm1(l2 - l1)) : l1 + Math.log1p(Math.exp(l2 - l1));
            return l <= limit;
        };
        final DoublePredicate multi = d -> {
            final double l1 = -s * Math.log(d);
            final double l2 = -s * Math.log1p(-d);
            final double rest = Math.max(l2, log4) + Math.log1p(Math.exp(-Math.abs(l2 - log4)));
            return rest - l1 >= -108 * LN2;
        };
        if (!finite.test(0.5)) {
            return null;
        }
        final double dF = negativeBandStart(finite);
        if (band == NegativeBand.FINITE) {
            return new double[] {dF, 0.5};
        }
        final double dS = negativeBandStart(multi);
        if (band == NegativeBand.MULTI) {
            return new double[] {Math.max(dF, dS), 0.5};
        }
        return dS > dF ? new double[] {dF, Math.nextDown(dS)} : null;
    }

    /**
     * Find the smallest {@code d} in {@code [MIN_VALUE, 0.5]} where the predicate is true.
     * The predicate must be monotonic (false then true) and true at 0.5.
     *
     * @param p Predicate.
     * @return d
     */
    private static double negativeBandStart(DoublePredicate p) {
        long lo = Double.doubleToRawLongBits(Double.MIN_VALUE);
        if (p.test(Double.MIN_VALUE)) {
            return Double.MIN_VALUE;
        }
        long hi = Double.doubleToRawLongBits(0.5);
        // p(lo) false, p(hi) true
        while (hi - lo > 1) {
            final long mid = (lo + hi) >>> 1;
            if (p.test(Double.longBitsToDouble(mid))) {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        return Double.longBitsToDouble(hi);
    }

    /**
     * Gets the intervals of {@code |a| < 1} with a distance {@code d} to the nearest
     * integer in {@code [d0, d1]}: {@code [d0, d1]} and {@code [1 - d1, 1 - d0]} (merged if
     * they overlap), limited to {@code [minA, maxA)} and {@code (0, 1)}.
     *
     * @param d0 Lower distance (inclusive).
     * @param d1 Upper distance (inclusive; {@code <= 1/2}).
     * @param minA Lower bound for |a|.
     * @param maxA Upper bound for |a| (exclusive).
     * @return the intervals {v0, v1} (inclusive)
     */
    private static double[][] negativeBandSmall(double d0, double d1, double minA, double maxA) {
        // Pole -1: |a| = 1 - d. 1 - v is exact for v in [1/2, 1).
        double lo = 1 - d1;
        if (1 - lo > d1) {
            lo = Math.nextUp(lo);
        }
        double hi = Math.min(1 - d0, Math.nextDown(1.0));
        if (1 - hi < d0) {
            hi = Math.nextDown(hi);
        }
        final double[][] iv = lo <= d1 ?
            new double[][] {{d0, hi}} :
            new double[][] {{d0, d1}, {lo, hi}};
        final double a0 = Math.max(minA, Double.MIN_VALUE);
        final double a1 = Math.nextDown(maxA);
        return Arrays.stream(iv)
            .map(v -> new double[] {Math.max(v[0], a0), Math.min(v[1], a1)})
            .filter(v -> v[0] <= v[1])
            .toArray(double[][]::new);
    }

    /**
     * Count the doubles {@code |a|} in {@code [minA, maxA)} (whole binades,
     * {@code 1 <= |a| < 2^52}) with a distance {@code d} to the nearest integer in
     * {@code [d0, 1/2]}.
     *
     * @param d0 Lower distance (inclusive).
     * @param minA Lower bound for |a| (power of 2).
     * @param maxA Upper bound for |a| (exclusive; power of 2).
     * @return the count
     */
    private static double negativeBandCount(double d0, double minA, double maxA) {
        double count = 0;
        for (int e = Math.getExponent(minA); e < Math.getExponent(maxA); e++) {
            // Per unit interval: u = j g, j in [1, 1/g - 1]
            final double g = Math.scalb(1.0, e - 52);
            final double j0 = Math.max(1, Math.ceil(d0 / g));
            final double j1 = Math.min(1 / g - 1, Math.floor((1 - d0) / g));
            if (j1 >= j0) {
                count += Math.scalb(j1 - j0 + 1, e);
            }
        }
        return count;
    }

    /**
     * Create test data for integer {@code s} and {@code a in [la, ua)}.
     * Samples can follow a log-uniform limiting distribution with full randomisation
     * of the 52-bit mantissa.
     * Used to generate data for the high-precision zeta functions.
     */
    @ParameterizedTest
    @CsvSource({
        // zeta called with 0 < a < 1. Use a close to 1:
        // 0.9999999999988898 =  1.0 - 10000 * 0x1p-53
        "2, 11, 0.9999999999988898, 1, false",
        // zeta called with a > 1.
        // Occurs when a > 2N with N the number of power terms in a zeta evaluation.
        "2, 11, 40, 41, true",
    })
    @Disabled("Used to generate test data")
    void testDataSampleIntegerS(int ls, int us,
                                double la, double ua, boolean uniforma) throws IOException {
        final SplittableRandom rng = new SplittableRandom(SEED);
        // Validate arguments
        Assertions.assertTrue(ls > 1);
        Assertions.assertTrue(us >= ls);
        Assertions.assertTrue(la >= 0);
        Assertions.assertTrue(ua > la);
        // Create samplers
        final int range = us - ls + 1;
        final DoubleSupplier s = () -> ls + rng.nextInt(range);
        final DoubleSupplier a = createSampler(rng, la, ua, uniforma);

        final int size = 3000;
        try (PrintStream out = getPrintStream(
            String.format("hzeta_is%s_%s_a%s_%s.txt",
                shortFormat(ls), shortFormat(us), shortFormat(la), shortFormat(ua)))) {
            for (int i = 0; i < size; i++) {
                out.printf("%s, %s%n", s.getAsDouble(), a.getAsDouble());
            }
        }
    }

    /**
     * Create test data for {@code s in [ls, us)} and {@code a in [la, ua)}.
     * Samples can follow a log-uniform limiting distribution with full randomisation
     * of the 52-bit mantissa.
     */
    @ParameterizedTest
    @CsvSource({
        "1.0000000000000002, 4, false, 1, 8, false",
        "1.0000000000000002, 4, false, 8, 32, false",
        "1.0000000000000002, 4, false, 32, 2.147483648E9, true",
        // Up to the asymptotic approximation.
        // (2^-53)^-19 is ~ 7.3e-304 so cannot generate sub-normal terms.
        // A separate method creates data with sub-normal terms and results.
        "1.0000000000000002, 19, true, 2.147483648E9, 1e16, true",
        "1.0000000000000002, 4, false, 0, 1, true",
        "1.0000000000000002, 4, false, 1e-16, 1e-14, false",
        "4, 32, true, 1, 8, false",
    })
    @Disabled("Used to generate test data")
    void testDataSample(double ls, double us, boolean uniforms,
                        double la, double ua, boolean uniforma) throws IOException {
        final SplittableRandom rng = new SplittableRandom(SEED);
        // Validate arguments
        Assertions.assertTrue(ls > 1);
        Assertions.assertTrue(us > ls);
        Assertions.assertTrue(la >= 0);
        Assertions.assertTrue(ua > la);
        // Create samplers
        final DoubleSupplier s = createSampler(rng, ls, us, uniforms);
        final DoubleSupplier a = createSampler(rng, la, ua, uniforma);

        final int size = 3000;
        try (PrintStream out = getPrintStream(
            String.format("hzeta_s%s_%s_a%s_%s.txt",
                shortFormat(ls), shortFormat(us), shortFormat(la), shortFormat(ua)))) {
            for (int i = 0; i < size; i++) {
                out.printf("%s, %s%n", s.getAsDouble(), a.getAsDouble());
            }
        }
    }

    /**
     * Create test data for {@code s > 1} and {@code a < 1}.
     *
     * <p>The sample variable for {@code s} is either {@code s-1} or {@code s} in
     * {@code 2^[ls, us)}. The sample variable for {@code a} is either {@code a} or
     * {@code 1-a} in {@code 2^[la, ua)}. Samples can follow a log-uniform limiting
     * distribution with full randomisation of the 52-bit mantissa.
     *
     * <p>Samples are accepted if the exponent of the first term {@code t0 = a^-s},
     * {@code log2(t0) = s * log2(1/a)}, is in {@code [minB, maxB)}. This allows sampling
     * under the curve {@code t0 = 2^maxB}; for example {@code maxB = 106} excludes the
     * region where zeta is computed as a single power {@code a^-s}. Use
     * {@code [0, Infinity)} to accept all samples.
     *
     * <p>The default sampling of {@code s-1} and {@code a} with all samples accepted
     * reproduces the original data.
     *
     * @param sVar Sample variable for s: {@code s-1} or {@code s}.
     * @param ls Lower bound exponent of the sample variable for s (inclusive).
     * @param us Upper bound exponent of the sample variable for s (exclusive).
     * @param uniforms If true sample s uniformly; otherwise log-uniformly.
     * @param aVar Sample variable for a: {@code a} or {@code 1-a}.
     * @param la Lower bound exponent of the sample variable for a (inclusive).
     * @param ua Upper bound exponent of the sample variable for a (exclusive).
     * @param uniforma If true sample a uniformly; otherwise log-uniformly.
     * @param minB Minimum exponent of t0 (inclusive).
     * @param maxB Maximum exponent of t0 (exclusive).
     * @param size Number of samples.
     */
    @ParameterizedTest
    @CsvSource({
        // Original data: s close to 1 is over-represented; a < 2^-53 is not sampled.
        "s-1, -52, 8, false, a, -53, 0, false, 0, Infinity, 50000",
        // s close to 1; a in [2^-106, 1) excluding the single power region.
        "s-1, -52, 0, false, a, -106, 0, false, 0, 106, 20000",
        // Moderate and large s (2 to 512) excluding the single power region.
        "s, 1, 9, false, a, -106, 0, false, 0, 106, 20000",
        // Single power region (t0 >= 2^106), including overflow
        "s, 0, 9, false, a, -53, 0, false, 106, 1100, 2000",
        // Large s with a close to 1 (including s > 2^31 for the pow workaround).
        // Excludes overflow of t0.
        "s, 8, 50, false, 1-a, -53, -1, false, 0, 1024, 5000",
    })
    @Disabled("Used to generate test data")
    void testDataSample01(String sVar, int ls, int us, boolean uniforms,
                          String aVar, int la, int ua, boolean uniforma,
                          double minB, double maxB, int size) throws IOException {
        final SplittableRandom rng = new SplittableRandom(SEED);
        // Validate arguments
        final boolean sm1 = "s-1".equals(sVar);
        final boolean oma = "1-a".equals(aVar);
        Assertions.assertTrue(sm1 || "s".equals(sVar), () -> "s variable: " + sVar);
        Assertions.assertTrue(oma || "a".equals(aVar), () -> "a variable: " + aVar);
        // s-1 >= 2^-52 so that s > 1; s >= 1 (s = 1 is rejected)
        Assertions.assertTrue(ls >= (sm1 ? -52 : 0));
        Assertions.assertTrue(us > ls);
        // a >= 2^MIN_EXPONENT; 1-a >= 2^-53 so that a < 1
        Assertions.assertTrue(la >= (oma ? -53 : Double.MIN_EXPONENT));
        Assertions.assertTrue(ua > la);
        Assertions.assertTrue(ua <= 0);
        Assertions.assertTrue(minB >= 0);
        Assertions.assertTrue(maxB > minB);
        // Create samplers
        final DoubleSupplier nextS = createSampler(rng, Math.scalb(1.0, ls), Math.scalb(1.0, us), uniforms);
        final DoubleSupplier nextA = createSampler(rng, Math.scalb(1.0, la), Math.scalb(1.0, ua), uniforma);
        final boolean filter = minB > 0 || maxB < Double.POSITIVE_INFINITY;

        final StringBuilder name = new StringBuilder("hzeta");
        name.append(sm1 ? "_sm1" : "_s").append(shortFormat(ls)).append('_').append(shortFormat(us));
        name.append(oma ? "_1ma" : "_a").append(shortFormat(la)).append('_').append(shortFormat(ua));
        if (filter) {
            name.append("_t0b").append(shortFormat(minB)).append('_')
                .append(maxB < Double.POSITIVE_INFINITY ? shortFormat(maxB) : "inf");
        }
        name.append(".txt");

        // Collect samples to report the rejection rate
        final ArrayList<double[]> data = new ArrayList<>(size);
        long rejects = 0;
        final double ln2 = Math.log(2);
        while (data.size() < size) {
            final double xs = nextS.getAsDouble();
            final double xa = nextA.getAsDouble();
            // Sampler was for s-1 or s
            final double s = sm1 ? 1 + xs : xs;
            // Sampler was for a or 1-a
            final double a = oma ? 1 - xa : xa;
            if (s <= 1) {
                rejects++;
                continue;
            }
            if (filter) {
                // log2(t0) = s * log2(1/a).
                // Use 1-a (exact for a in [0.5, 1)) for accuracy when a is close to 1.
                final double l = a >= 0.5 ? -Math.log1p(-(1 - a)) / ln2 : -Math.log(a) / ln2;
                final double b = s * l;
                if (!(b >= minB && b < maxB)) {
                    rejects++;
                    continue;
                }
            }
            data.add(new double[] {s, a});
        }

        try (PrintStream out = getPrintStream(name.toString())) {
            out.printf("# %s in 2^[%d, %d) %s%n", sVar, ls, us, uniforms ? "uniform" : "log-uniform");
            out.printf("# %s in 2^[%d, %d) %s%n", aVar, la, ua, uniforma ? "uniform" : "log-uniform");
            if (filter) {
                out.printf("# Filtered: log2(a^-s) in [%s, %s)%n", minB, maxB);
                out.printf("# Rejection rate: %.5g%n", (double) rejects / (rejects + size));
            }
            data.forEach(x -> out.printf("%s, %s%n", x[0], x[1]));
        }
    }

    /**
     * Create test data for {@code s > a + N} where the tail series may eventually diverge
     * as the Pochammer term (s)_2k-1 (eventually) grows faster than the power term reduces.
     *
     * @see #testTailConvergenceDD(int, boolean, int, int, int, int)
     */
    @ParameterizedTest
    @CsvSource({
        // Set using 2^-s where the full precision of the result of any term (a+k)^-s is below
        // the min double value:
        // double 1075
        // double-double 1075+53 = 1128
        "1075, 9",
        "1128, 15",
        // Maximum s used in the total cancellation case (only requires double precision)
        "1837, 9",
    })
    @Disabled("Used to generate test data")
    void testDataTailConvergence(int maxS, int n) throws IOException {
        // Validate arguments
        Assertions.assertTrue(maxS > n);
        Assertions.assertTrue(n > 1);
        final SplittableRandom rng = new SplittableRandom(SEED);
        // Create samplers
        final IntSupplier s = () -> n + rng.nextInt(maxS - n);

        final int size = 3000;
        // Limit a to the range where a^-s will not be significantly larger than (a+n)^-s
        final double minA = 1.5;
        try (PrintStream out = getPrintStream(
            String.format("hzeta_s%d_%d_tail.txt", n, maxS))) {
            for (int i = 0; i < size; i++) {
                final double ss = s.getAsInt();
                final double a = rng.nextDouble(Math.max(minA, ss - 2 * n), ss);
                out.printf("%s, %s%n", ss, a);
            }
        }
    }

    /**
     * Create data within a line for the zeta domain for (s, a) == x.
     * The line is loaded from a CSV file using records: s, a, z.
     * The file should contain reference data from an independent zeta implementation.
     * The expected value must be provided as a power of 2.
     *
     * <p>Any points not close to the line are discard. This can occur
     * when 2^b approaches zero. Trapezoids are created under each successive
     * pair of points (a_i, a_(i+1)). The size of the trapezoid is computed
     * and then sampled are generated across the entire domain under the line
     * by sampling a trapezoid proportional to its area, then sampling randomly
     * with the trapezoid by rejection sampling.
     *
     * <p>Note that data can only be generated within the bounds defined
     * by the input file. Points on the curve can be discarded using the parameters
     * [minS, maxS] and [minA, maxA] to bracket the range. Ranges are ignored
     * if the lower and upper bounds match.
     *
     * @see #testDataSubNormalDomain(int)
     */
    @ParameterizedTest
    @CsvSource({
        // "hzeta_2p-1022.csv, -1022, 1e-6, 50000, 0, 0, 0, 0",
        "hzeta_2p-1075.csv, -1075, 1e-6, 50000, 0, 0, 0, 0",
    })
    @Disabled("Used to generate test data")
    void testDataWithinDomain(String filename, int b, double eps, int samples,
        double minS, double maxS, double minA, double maxA) throws IOException {
        // Compute the filtering of values using normal numbers
        int offset = Double.MIN_EXPONENT + 53 - b;
        final boolean scaled = offset > 0;
        double t;
        BigDecimal scale = null;
        if (scaled) {
            // Scale back to within a normal number
            t = Math.scalb(1.0, b + offset);
            scale = new BigDecimal(BigInteger.ONE.shiftLeft(offset));
        } else {
            t = Math.scalb(1.0, b);
        }
        Assertions.assertTrue(t > 0, "Outside the scaling range of a double");
        Assertions.assertTrue(eps >= 0);
        final DoublePredicate filterS = minS < maxS ? s -> s < minS || s > maxS : s -> false;
        final DoublePredicate filterA = minA < maxA ? a -> a < minA || a > maxA : a -> false;
        final ArrayList<double[]> points = new ArrayList<>();
        final double delta = t * eps;
        int removed = 0;
        try (DataReader in = new DataReader(filename)) {
            while (in.next()) {
                try {
                    double z;
                    if (scaled) {
                        z = in.getBigDecimal(2).multiply(scale, MathContext.DECIMAL64).doubleValue();
                    } else {
                        z = in.getDouble(2);
                    }
                    // Ignore z not close to the target
                    if (Math.abs(z - t) > delta) {
                        removed++;
                        continue;
                    }
                    final double s = in.getDouble(0);
                    final double a = in.getDouble(1);
                    // Ignore outside the configured ranges
                    if (filterS.test(s) || filterA.test(a)) {
                        removed++;
                        continue;
                    }
                    points.add(new double[] {s, a, z});
                } catch (final NumberFormatException ex) {
                    Assertions.fail("Failed to load data: " + Arrays.toString(in.getFields()), ex);
                }
            }
        } catch (final IOException ex) {
            Assertions.fail("Failed to load data: " + filename, ex);
        }

        // If any a or s are the same then use the record closest to t
        final Comparator<double[]> cs = Comparator.comparingDouble(k -> k[0]);
        final Comparator<double[]> ca = Comparator.comparingDouble(k -> k[1]);
        // Sort by s then a
        points.sort(cs.thenComparing(ca));
        int current = 0;
        for (int i = 1; i < points.size(); i++) {
            if (points.get(i)[0] == points.get(current)[0]) {
                // Keep the result closest to t
                if (Math.abs(points.get(i)[2] - t) < Math.abs(points.get(current)[2] - t)) {
                    points.set(current, null);
                    current = i;
                } else {
                    points.set(i, null);
                }
                removed++;
            } else {
                current = i;
            }
        }
        points.removeIf(x -> x == null);

        // Sort by a then s
        points.sort(ca.thenComparing(cs));
        current = 0;
        for (int i = 1; i < points.size(); i++) {
            if (points.get(i)[1] == points.get(current)[1]) {
                // Keep the result closest to t
                if (Math.abs(points.get(i)[2] - t) < Math.abs(points.get(current)[2] - t)) {
                    points.set(current, null);
                    current = i;
                } else {
                    points.set(i, null);
                }
                removed++;
            } else {
                current = i;
            }
        }
        points.removeIf(x -> x == null);

        // Data is now sorted by ascending a. It should be descending for s.
        // If not then the curve is not always at 2^b and data generation will not
        // represent the space under the curve a 2^b. We could continue
        // and sample anyway. But we fail and require a better input curve.
        double maxD = 0;
        for (int i = 0; i < points.size(); i++) {
            final double d = Math.abs(points.get(i)[2] - t);
            maxD = Math.max(maxD, d);
            if (i != 0) {
                Assertions.assertTrue(points.get(i)[0] < points.get(i - 1)[0]);
            }
        }
        Assertions.assertTrue(points.size() > 1, "No points to create samples under the curve");

        // Create right trapezoids under the curve for all a-axis points.
        // The two right angles are between the base along the a-axis and the heights in s.
        // We have n-1 regions. First convert the double to raw bits
        // and subtract from the minimum to sample. This is the number of double
        // values between the min and the curve point.
        // Then compute the the width and area.
        final long[] w = new long[points.size()];
        final long[] h = new long[points.size()];
        final long bitsS = Double.doubleToRawLongBits(Math.nextUp(1.0));
        for (int i = 0; i < points.size(); i++) {
            double[] p = points.get(i);
            // The height is sampled from the minimum to the highest point of the trapezoid
            h[i] = Double.doubleToLongBits(p[0]) - bitsS;
            // The width is sampled using the difference between parallel side
            w[i] = Double.doubleToLongBits(p[1]);
            Assertions.assertTrue(h[i] > 0);
            Assertions.assertTrue(w[i] > 0);
        }
        final double[] probability = new double[w.length - 1];
        double total = 0;
        for (int i = 0; i < probability.length; i++) {
            // Area = width * height at the middle
            probability[i] = (double) (w[i + 1] - w[i]) * ((h[i + 1] + h[i]) >>> 1);
            total += probability[i];
        }
        // Sample probability = area / total
        for (int i = 0; i < probability.length; i++) {
            probability[i] /= total;
        }
        // Sample trapezoids uniformly. Then sample within
        // the chosen trapezoid uniformly. Rejection should be < 50%.
        // For consistency we keep the same random source as other tests.
        final SplittableRandom rng = new SplittableRandom(SEED);
        final SharedStateDiscreteSampler sampler =
            AliasMethodDiscreteSampler.of(rng::nextLong, probability);
        int rejects = 0;
        // This could write directly to the output file.
        // For convenience the data are sorted by a to allow slicing the
        // data to domains supported by reference implementations.
        final ArrayList<double[]> data = new ArrayList<>(samples);
        final int ilogb0 = ilogb(0);
        final int[] values = doReporting() ? new int[ilogb(Double.POSITIVE_INFINITY) - ilogb0 + 1] : null;
        for (int n = 0; n < samples; n++) {
            final int i = sampler.sample();
            final long h1 = h[i];
            final long h2 = h[i + 1];
            final long wa = w[i + 1] - w[i];
            // Rejection sampling is worse case 50% rejection if h2 ~ 0 and this is
            // a right angled triangle. h2 < h1 due to the prior check in descending s.
            //
            // h1
            // |      h2
            // |      |
            // |      |
            // +--wa--+
            long s;
            long a;
            for (;;) {
                s = rng.nextLong(h1);
                a = rng.nextLong(wa);
                if (s > h2) {
                    // Check if the height is below the line joining h1 to h1.
                    // Interpolate
                    final double x = (double) a / wa;
                    final long y = (long) ((1 - x) * h1 + x * h2);
                    if (s >= y) {
                        rejects++;
                        continue;
                    }
                }
                break;
            }
            // Map the raw bits back to double values
            final double[] x = {Double.longBitsToDouble(bitsS + s),
                                Double.longBitsToDouble(w[i] + a)};
            data.add(x);
            if (values != null) {
                // Get the value
                final double z = zeta(x[0], x[1], Context.DOUBLE_REF);
                values[ilogb(z) - ilogb0]++;
            }
        }
        if (values != null) {
            for (int i = 0; i < values.length; i++) {
                if (values[i] != 0) {
                    report("2^%d = %d%n", i + ilogb0, values[i]);
                }
            }
        }
        data.sort(ca.thenComparing(cs));
        // Write the data directly to file. Name the file using range filters and the target power.
        String rangeS = "";
        String rangeA = "";
        if (minS < maxS) {
            rangeS = String.format("_s%s_%s", shortFormat(minS), shortFormat(maxS));
        }
        if (minA < maxA) {
            rangeA = String.format("_a%s_%s", shortFormat(minA), shortFormat(maxA));
        }
        try (PrintStream out = getPrintStream(
            String.format("hzeta_domain_%s%s2p%d.txt", rangeS, rangeA, b))) {
            // Report statistics on the data
            out.printf("# Input: %s%n", filename);
            out.printf("# Target: 2^%d%n", b);
            if (minS < maxS) {
                out.printf("# Filtered: s in [%s, %s]%n", minS, maxS);
            }
            if (minA < maxA) {
                out.printf("# Filtered: a in [%s, %s]%n", minA, maxA);
            }
            out.printf("# Points: %d / %d%n", points.size(), points.size() + removed);
            out.printf("# Max relative deviation = %.5g%n", maxD / t);
            final double[] copy = probability.clone();
            Arrays.sort(copy);
            out.printf("# Region sample probability: Mean %s; Median %s%n",
                1.0 / probability.length, copy[copy.length >>> 1]);
            out.printf("# Samples: %d%n", samples);
            out.printf("# Rejection rate: %.5g%n", (double) rejects / samples);
            data.forEach(x -> out.printf("%s, %s%n", x[0], x[1]));
        }
    }

    /**
     * Create test data for integer {@code s} within the domain bounded by two contours
     * of the zeta function.
     *
     * <p>The input files should contain reference data from an independent zeta
     * implementation for integer {@code s} with the expected value {@code 2^b}, e.g.
     * created using {@link #testDataSubNormalDomainDD(int, int)}. Zeta is decreasing
     * in {@code a}, so the contour {@code 2^bl} provides the lower bound on {@code a}
     * and the contour {@code 2^bu} the upper bound ({@code bl > bu}). A contour
     * file may be omitted (empty) and the bound is then set by the range
     * {@code [minA, maxA]}. The range is ignored if the lower and upper bounds match.
     *
     * <p>Contour rows not within a relative {@code eps} of the target are an error,
     * except for an upper bound at the search limit {@code a = 2^53}, which is used
     * when the root was not bracketed.
     *
     * <p>For each {@code s} in {@code [minS, maxS]} the range of {@code a} is the
     * bounds clipped to {@code [minA, maxA]}. The value {@code s} is sampled
     * using the number of representable doubles in the range of {@code a} as the
     * weight; or with equal weight for each {@code s}. The value {@code a} is
     * then sampled uniformly from the representable doubles in its range.
     */
    @ParameterizedTest
    @CsvSource({
        "hzeta_is_2p108.csv, 108, hzeta_is_2p-1075.csv, -1075, 1e-6, 50000, 2, 1837, 0, 0, false",
        "hzeta_is_2p108.csv, 108, hzeta_is_2p-1075.csv, -1075, 1e-6, 50000, 2, 1837, 0, 0, true",
    })
    @Disabled("Used to generate test data")
    void testDataWithinDomainDD(String lowerFile, int bl, String upperFile, int bu,
        double eps, int samples, int minS, int maxS, double minA, double maxA,
        boolean equalWeight) throws IOException {
        Assertions.assertTrue(bl > bu, "Lower bound contour must be above the upper bound contour");
        Assertions.assertTrue(2 <= minS && minS <= maxS, "Invalid s range");
        final boolean rangeA = minA < maxA;
        // Bounds on a for each s. Default to the range of positive doubles.
        final int n = maxS - minS + 1;
        final double[] lower = new double[n];
        final double[] upper = new double[n];
        Arrays.fill(lower, rangeA ? minA : Double.MIN_VALUE);
        Arrays.fill(upper, rangeA ? maxA : Double.MAX_VALUE);
        final double[] maxD = new double[2];
        final boolean hasLower = loadContour(lowerFile, bl, eps, minS, lower, Math::max, maxD, 0);
        final boolean hasUpper = loadContour(upperFile, bu, eps, minS, upper, Math::min, maxD, 1);

        // Weights for each s
        final double[] probability = new double[n];
        final long[] base = new long[n];
        final long[] count = new long[n];
        // Exact sum: the total count can exceed a long
        BigInteger totalCount = BigInteger.ZERO;
        int used = 0;
        for (int i = 0; i < n; i++) {
            final long lo = Double.doubleToRawLongBits(lower[i]);
            final long hi = Double.doubleToRawLongBits(upper[i]);
            if (hi >= lo) {
                base[i] = lo;
                count[i] = hi - lo + 1;
                probability[i] = equalWeight ? 1 : count[i];
                totalCount = totalCount.add(BigInteger.valueOf(count[i]));
                used++;
            }
        }
        Assertions.assertTrue(used > 0, "No domain to sample");
        final double total = equalWeight ? used : totalCount.doubleValue();
        for (int i = 0; i < n; i++) {
            probability[i] /= total;
        }

        // For consistency we keep the same random source as other tests.
        final SplittableRandom rng = new SplittableRandom(SEED);
        final SharedStateDiscreteSampler sampler =
            AliasMethodDiscreteSampler.of(rng::nextLong, probability);
        final ArrayList<double[]> data = new ArrayList<>(samples);
        for (int k = 0; k < samples; k++) {
            final int i = sampler.sample();
            final double a = Double.longBitsToDouble(base[i] + rng.nextLong(count[i]));
            data.add(new double[] {minS + i, a});
        }
        // Sort by a then s
        final Comparator<double[]> cs = Comparator.comparingDouble(x -> x[0]);
        final Comparator<double[]> ca = Comparator.comparingDouble(x -> x[1]);
        data.sort(ca.thenComparing(cs));

        // Name the file using the range filters and the bounding contours
        final StringBuilder name = new StringBuilder(64)
            .append("hzeta_is").append(minS).append('_').append(maxS);
        if (rangeA) {
            name.append("_a").append(shortFormat(minA)).append('_').append(shortFormat(maxA));
        }
        if (hasLower) {
            name.append("_2p").append(bl);
        }
        if (hasUpper) {
            name.append("_2p").append(bu);
        }
        if (equalWeight) {
            name.append("_eq");
        }
        name.append(".txt");
        try (PrintStream out = getPrintStream(name.toString())) {
            out.printf("# Integer s in [%d, %d]%n", minS, maxS);
            if (hasLower) {
                out.printf("# Lower bound for a: %s (2^%d); max relative deviation = %.5g%n",
                    lowerFile, bl, maxD[0]);
            }
            if (hasUpper) {
                out.printf("# Upper bound for a: %s (2^%d); max relative deviation = %.5g%n",
                    upperFile, bu, maxD[1]);
            }
            if (rangeA) {
                out.printf("# Filtered: a in [%s, %s]%n", minA, maxA);
            }
            out.printf("# Sampled s: %d / %d%n", used, n);
            out.printf("# Representable (s, a): %s%n", totalCount);
            out.printf("# Weight per s: %s%n", equalWeight ? "equal" : "number of doubles in a");
            out.printf("# Samples: %d%n", samples);
            data.forEach(x -> out.printf("%d, %s%n", (int) x[0], x[1]));
        }
    }

    /**
     * Load a contour of zeta(s, a) = 2^b for integer s and combine the value a
     * with the current bound for each s.
     *
     * @param filename Contour file (ignored if null or empty).
     * @param b Contour target 2^b.
     * @param eps Relative tolerance for the contour value.
     * @param minS Value of s for index 0 of the bounds.
     * @param bounds Bounds on a for each s.
     * @param op Operator to combine the current bound with the contour a.
     * @param maxD Maximum relative deviation of the contour value from the target.
     * @param index Index for the maximum deviation.
     * @return true if the contour was loaded
     */
    private static boolean loadContour(String filename, int b, double eps, int minS,
            double[] bounds, DoubleBinaryOperator op, double[] maxD, int index) {
        if (filename == null || filename.isEmpty()) {
            return false;
        }
        final BigDecimal t = b < 0 ?
            BigDecimal.ONE.divide(new BigDecimal(BigInteger.ONE.shiftLeft(-b))) :
            new BigDecimal(BigInteger.ONE.shiftLeft(b));
        final boolean[] seen = new boolean[bounds.length];
        try (DataReader in = new DataReader(filename)) {
            while (in.next()) {
                final double s = in.getDouble(0);
                final double a = in.getDouble(1);
                Assertions.assertEquals((int) s, s, () -> "Non-integer s: " + Arrays.toString(in.getFields()));
                final int i = (int) s - minS;
                if (i < 0 || i >= bounds.length) {
                    continue;
                }
                Assertions.assertFalse(seen[i], () -> "Duplicate s: " + Arrays.toString(in.getFields()));
                seen[i] = true;
                final double d = Math.abs(in.getBigDecimal(2).divide(t, MathContext.DECIMAL64).doubleValue() - 1);
                // A root may not be bracketed for a negative target; the search limit is used
                if (!(b < 0 && a == 0x1.0p53)) {
                    Assertions.assertTrue(d <= eps,
                        () -> "Contour value not at target 2^" + b + ": " + Arrays.toString(in.getFields()));
                    maxD[index] = Math.max(maxD[index], d);
                }
                bounds[i] = op.applyAsDouble(bounds[i], a);
            }
        } catch (final IOException ex) {
            Assertions.fail("Failed to load data: " + filename, ex);
        }
        for (int i = 0; i < seen.length; i++) {
            final int s = i + minS;
            Assertions.assertTrue(seen[i], () -> "Missing s=" + s + " in " + filename);
        }
        return true;
    }

    /**
     * Get integer exponent of a floating-point value.
     *
     * <p>In contrast to {@link Math#getExponent(double)} this handles
     * sub-normal numbers by computing the number of leading zeros in the mantissa
     * and shifting the unbiased exponent. The result is that for all finite, non-zero,
     * numbers {@code x}, the magnitude of {@code scalb(x, -ilogb(x))} is
     * always in the range {@code [1, 2)}.
     *
     * <p>This method is a functional equivalent of the c function ilogb(double)
     * modified to not raise exceptions for special cases of numbers that are not
     * finite non-zero.
     *
     * <p>Special cases:
     *
     * <ul>
     * <li>If the argument is NaN or infinite, then the result is
     * {@link Double#MAX_EXPONENT} + 1 = 1024.</li>
     * <li>If the argument is zero, then the result is
     * {@link Double#MIN_EXPONENT} - 53 = -1075.</li>
     * </ul>
     *
     * @param x the value
     * @return The unbiased exponent of the value to be used for scaling
     * @see Math#getExponent(double)
     * @see Math#scalb(double, int)
     * @see <a href="https://www.cplusplus.com/reference/cmath/ilogb/">ilogb</a>
     */
    private static int ilogb(double x) {
        // Only interested in the exponent and mantissa so remove the sign bit
        final long bits = Double.doubleToRawLongBits(x) & Long.MAX_VALUE;
        // Get the unbiased exponent
        int exp = (int) (bits >>> 52) - 1023;

        // No case to distinguish nan/inf
        // Handle sub-normal numbers
        if (exp == Double.MIN_EXPONENT - 1) {
            // Special case for zero
            if (bits == 0) {
                return Double.MIN_EXPONENT - 53;
            }
            // A sub-normal number has an exponent below -1022. The amount below
            // is defined by the number of shifts of the most significant bit in
            // the mantissa that is required to get a 1 at position 53 (i.e. as
            // if it were a normal number with assumed leading bit)
            final long mantissa = bits & 0x000f_ffff_ffff_ffffL;
            exp -= Long.numberOfLeadingZeros(mantissa << 12);
        }
        return exp;
    }

    /**
     * Create a line in the zeta domain for (s, a) where the result is sub-normal.
     * For any {@code (s',a') < (s,a)} the result will be sub-normal or normal.
     * This is the region where the function should support accurate evaluation.
     *
     * <p>This uses the current test implementation to find (s, a). These are recorded
     * to file for independent evaluation.
     */
    @ParameterizedTest
    // TODO:
    // This uniformly steps through s or a. It should increase the number
    // of steps when the line is more convex.
    // Ideally each trapezoid under the curve should be the same area, and
    // the segment between the points (top of trapezoid) should not deviate
    // far from the curve below it.
    @ValueSource(ints = {-1020, -1021, -1022, -1023, -1049, -1065, -1075})
    @Disabled("Used to generate test data")
    void testDataSubNormalDomain(int b) throws IOException {
        // Configure for high accuracy with a scaled result.
        // Scaling by 2^106 allows the solver to find roots with a normal number
        final Context context = Context.DOUBLE_REF.addOptions(Context.SCALED_RESULT);
        final DoubleBinaryOperator zeta = (s, a) -> HurwitzZetaTest.zeta(s, a, context);
        final BrentSolver solver = new BrentSolver(0, 0, 0);

        // Map zeta(a, s) = t using n points
        // This can be changed to a lower value, e.g. 2^-(1022 + 23)
        final double t = Math.scalb(1.0, b + 106);
        final int n = 1000;
        final ArrayList<double[]> points = new ArrayList<>();

        // Map zeta(a, s) = t using a
        final double minA = Math.nextUp(1.0);
        final double maxA = 0x1p53;
        // zeta(2^61, 1+2^-52) = 4.377e-223
        // zeta(2^62, 1+2^-52) = 1.916e-445
        final double maxS = solver.findRoot(s -> zeta.applyAsDouble(s, minA) - t, 0x1p61, 0x1p62);
        // zeta(20, 2^53) = 3.65e-289
        // zeta(21, 2^53) = 4.04e-321
        // zeta(22, 2^53) = 4.28e-337
        final double minS = solver.findRoot(s -> zeta.applyAsDouble(s, maxA) - t, 20, 22);

        // a in (1, 2^53]
        // Expecting s in [20.2, 3.19e18]
        // Interpolate a in uniform steps to find s
        final DoubleSupplier nextA = createRange(n, minA, maxA, false);
        for (int i = 0; i < n; i++) {
            double a = nextA.getAsDouble();
            double s;
            try {
                s = solver.findRoot(x -> zeta.applyAsDouble(x, a) - t, minS, maxS);
            } catch (IllegalArgumentException e) {
                // Can occur at the ends of the range as the root is at the end of the
                // bracket: zeta(maxS, minA) and zeta(minS, maxA) are close to the target
                // but may be on either side. The root is known by construction.
                if (a == minA) {
                    s = maxS;
                } else if (a == maxA) {
                    s = minS;
                } else {
                    Assertions.fail(e.getMessage() + ": a=" + a);
                    return;
                }
            }
            points.add(new double[] {s, a, zeta.applyAsDouble(s, a)});
        }

        // Map zeta(a, s) = t using s
        final DoubleSupplier nextS = createRange(n, minS, maxS, false);
        for (int i = 0; i < n; i++) {
            double s = nextS.getAsDouble();
            double a;
            try {
                a = solver.findRoot(x -> zeta.applyAsDouble(s, x) - t, minA, maxA);
            } catch (IllegalArgumentException e) {
                // Can occur at the ends of the range (see above)
                if (s == minS) {
                    a = maxA;
                } else if (s == maxS) {
                    a = minA;
                } else {
                    Assertions.fail(e.getMessage() + ": s=" + s);
                    return;
                }
            }
            points.add(new double[] {s, a, zeta.applyAsDouble(s, a)});
        }

        // Note:
        // Mapping s to a can create duplicates for a as a -> 1 and may create zeros.
        // This occurs when zeta(s, a) = 0 is closer to t than zeta(s, nextDown(a)):
        // zeta(2.02294791067527501E18, 1.0000000000000004) = 0
        // zeta(2.02294791067527501E18, 1.0000000000000002) = 8.35e-196

        // Sort by a (descending) then s and check the zeta result is descending for increasing s
        final Comparator<double[]> cs = Comparator.comparingDouble(k -> k[0]);
        final Comparator<double[]> ca = Comparator.comparingDouble(k -> -k[1]);
        points.sort(ca.thenComparing(cs));
        double[] previous = points.get(0);
        for (int i = 1; i < points.size(); i++) {
            final double[] current = points.get(i);
            if (current[1] == previous[1]) {
                Assertions.assertTrue(current[2] <= previous[2]);
            }
            previous = current;
        }
        // Sort by s then a (descending) and check the zeta result is ascending for decreasing a
        points.sort(cs.thenComparing(ca));
        previous = points.get(0);
        for (int i = 1; i < points.size(); i++) {
            final double[] current = points.get(i);
            if (current[0] == previous[0]) {
                Assertions.assertTrue(current[2] >= previous[2]);
            }
            previous = current;
        }

        try (PrintStream out = getPrintStream(String.format("hzeta_2p%d.txt", b))) {
            out.printf("# zeta(s, a) ~ 2^%d%n", b);
            // Points are sorted by s then a: skip duplicates (e.g. the end points)
            double[] last = {Double.NaN, Double.NaN};
            for (final double[] k : points) {
                if (k[0] != last[0] || k[1] != last[1]) {
                    out.printf("%s, %s%n", k[0], k[1]);
                    last = k;
                }
            }
        }
    }

    /**
     * Create a line in the zeta domain for (s, a) where the result is sub-normal.
     * For any {@code (s',a') < (s,a)} the result will be sub-normal or normal.
     * This is the region where the function should support accurate evaluation.
     *
     * <p>This uses the current test implementation to find (s, a). These are recorded
     * to file for independent evaluation.
     */
    @ParameterizedTest
    @CsvSource({
        // Reflection identity must use max s=1837.
        // zeta(1837, 1.5) = 3.31e-324
        "1837, -1075",
        // Upper limit for a < 1: above 2^108 zeta(s, a) = a^-s in double-double precision.
        // a^-s >= 2^107 * zeta(s, 1 + a) as zeta(s, 1 + a) <= zeta(2) < 2.
        "1837, 108",
    })
    @Disabled("Used to generate test data")
    void testDataSubNormalDomainDD(int maxS, int b) throws IOException {
        // Configure for high accuracy
        final Context context = Context.of(40, 106);
        // This may target numbers that are outside the domain of a double.
        // Use a log representation of the double-double result.
        // Requires mapping log2 exponents to base e logarithm.
        // log(x) = log2(x) * log(2)
        final double ln2 = Math.log(2);
        final int[] e = {0};
        final BiFunction<Integer, Double, DD> zeta = (s, a) -> {
            DD r = HurwitzZetaTest.zeta(s, DD.of(a), null, e, context);
            // Map the double-double result to a log result
            // log(x + xx) = log(x * (1+xx/x))
            //             = log(x) + log1p(xx/x)
            // Note: The round-off may be useless if log(x) is not exact
            // but will be monotonic which allows root finding
            return DD.ofSum(Math.log(r.hi()), Math.log1p(r.lo() / r.hi())).add(e[0] * ln2);
        };
        final BrentSolver solver = new BrentSolver(0, 0, 0);

        // Map zeta(a, s) = t using n points
        // This can be changed to a lower value
        // log(2^b)
        final double t = b * ln2;
        final ArrayList<double[]> points = new ArrayList<>();

        // Map zeta(a, s) = t using s
        for (int i = 2; i <= maxS; i++) {
            final int s = i;
            final double minA;
            final double maxA;
            if (b > 0) {
                // Target is above zeta(s, 1) <= zeta(2) < 2: the root is in a < 1.
                // zeta(s, a) > a^-s so a^-s = 2^b is a lower bound for the root.
                // A small margin allows for rounding of the bound.
                minA = Math.pow(2, (double) -b / s) * (1 - 0x1.0p-20);
                maxA = 1;
            } else {
                // Target is below zeta(s, 1) > 1: the root is in a > 1.
                minA = Math.nextUp(1.0);
                maxA = 0x1p53;
            }
            double a;
            // Note: This starts at s=2. The first s that achieves a sub-normal result
            // with max a is (2^53)^-s = 2^-1022 => s = -log2(2^1022) / log2(2^53) = 19.28.
            // The target may be lower. Catch the no bracket exception and use maxA.
            // A positive target always has a bracket.
            try {
                a = solver.findRoot(x -> zeta.apply(s, x).subtract(t).hi(), minA, maxA);
                // Debug the result
                final DD z = HurwitzZetaTest.zeta(s, DD.of(a), null, e, context);
                // Check z ~ 1.0 * 2^b or 0.5 * 2^(b+1)
                Assertions.assertTrue(b <= e[0] && e[0] <= b + 1,
                    () -> "Failed to find target: " + toBigDecimal(z, e[0]));
                final double expected = e[0] == b ? 1.0 : 0.5;
                Assertions.assertEquals(expected, z.hi(), expected * 1e-12,
                    () -> "Failed to find target: " + toBigDecimal(z, e[0]));
            } catch (IllegalArgumentException ex) {
                if (b > 0) {
                    throw ex;
                }
                a = maxA;
            }
            points.add(new double[] {s, a});
        }

        try (PrintStream out = getPrintStream(String.format("hzeta_is_2p%d.txt", b))) {
            out.printf("# zeta(s, a) ~ 2^%d%n", b);
            points.forEach(k -> out.printf("%s, %s%n", k[0], k[1]));
        }
    }

    /**
     * Create the overflow contour {@code zeta(s, a) ~ 2^1024} for real {@code s} and
     * {@code a < 1}. Points just above the contour (smaller {@code a} or larger {@code s})
     * have an infinite result; points below it a finite result. Testing against the contour
     * asserts the function can compute the largest finite results and returns infinity
     * when the result overflows (the a < 1 counterpart of the 2^-1075 contour for a > 1).
     *
     * <p>On this contour {@code zeta(s, a) = a^-s} in double precision:
     * {@code zeta(s, a) = a^-s + zeta(s, 1 + a)} with
     * {@code zeta(s, 1 + a) <= zeta(s, 1) <= 1 / (s - 1) + 1 <= 2^52 + 1}, which is below
     * {@code 2^-970} relative to {@code a^-s ~ 2^1024}. The roots therefore solve
     * {@code a^-s = 2^1024}, i.e. {@code s log2(a) = -1024}, and do not depend on the zeta
     * implementation. The power is evaluated as {@code (a^(-s/2) * 2^-512)^2} using
     * {@link HurwitzZeta#safePow(double, double)} (accurate for large {@code s} near
     * {@code a = 1}); this has an error of a few ulp, so a root is within about 1 ulp of
     * the closest double where one ulp changes the result by less than this (small
     * {@code s} at fixed {@code s}: one ulp of {@code a} changes {@code a^-s} by
     * {@code s ulp(a) / a}). The independent evaluation decides on which side of the
     * overflow threshold each point lies.
     *
     * <p>The contour runs from {@code s = 1 + 2^-52} (a ~ 2^-1024, sub-normal) to
     * {@code a = 1 - 2^-53} (s ~ 6.39e18). Roots are found for {@code n} values in each of:
     * <ul>
     * <li>{@code a} uniform in its bits (solve for s): small {@code a} with {@code s} near 1;
     * <li>{@code a} in [0.5, 1) uniform in the bits of {@code 1 - a} (solve for s): large
     * {@code s} ({@code 1 - a ~ 1024 ln 2 / s}), including {@code s > 2^31} where
     * {@code safePow} corrects {@code Math.pow};
     * <li>{@code s} uniform in its bits (solve for a).
     * </ul>
     * The ranges include their end points. Near {@code a = 1} one ulp of {@code a} changes
     * {@code a^-s} by a large factor ({@code exp(709 / k)} at {@code 1 - a = k 2^-53}), so a
     * root in {@code a} at fixed {@code s} can have a result far from {@code 2^1024}; these
     * rows are valid data (a clearly finite or infinite result) and are counted in the
     * header. Roots in {@code s} at fixed {@code a} are always near the threshold (one ulp
     * of {@code s} changes the result by ~1.6e-13 relative).
     *
     * <p>The rows (s, a) are written sorted by {@code s}; duplicates are removed.
     *
     * @param n Number of points for each enumeration.
     */
    @ParameterizedTest
    @ValueSource(ints = {1000})
    @Disabled("Used to generate test data")
    void testDataOverflowDomain(int n) throws IOException {
        final double minS = Math.nextUp(1.0);
        final double maxA = Math.nextDown(1.0);
        final double minA = overflowRootA(minS);
        final double maxS = overflowRootS(maxA);
        final ArrayList<double[]> points = new ArrayList<>();

        // Uniform in bits(a): solve s
        final DoubleSupplier nextA = createRange(n, minA, maxA, false);
        for (int i = 0; i < n; i++) {
            final double a = nextA.getAsDouble();
            points.add(new double[] {overflowRootS(a), a});
        }
        // a in [0.5, 1): uniform in bits(1 - a): solve s. 1 - a is exact.
        final DoubleSupplier nextD = createRange(n, 0x1.0p-53, 0.5, false);
        for (int i = 0; i < n; i++) {
            final double a = 1 - nextD.getAsDouble();
            points.add(new double[] {overflowRootS(a), a});
        }
        // Uniform in bits(s): solve a
        final DoubleSupplier nextS = createRange(n, minS, maxS, false);
        for (int i = 0; i < n; i++) {
            final double s = nextS.getAsDouble();
            points.add(new double[] {s, overflowRootA(s)});
        }

        // Sort by s then a; remove duplicates; a must be non-decreasing with s
        points.sort(Comparator.<double[]>comparingDouble(k -> k[0]).thenComparingDouble(k -> k[1]));
        final ArrayList<double[]> rows = new ArrayList<>();
        int above = 0;
        int far = 0;
        for (final double[] p : points) {
            if (!rows.isEmpty()) {
                final double[] q = rows.get(rows.size() - 1);
                if (q[0] == p[0] && q[1] == p[1]) {
                    continue;
                }
                Assertions.assertTrue(q[1] <= p[1],
                    () -> "Contour not monotonic: " + Arrays.toString(q) + " " + Arrays.toString(p));
            }
            rows.add(p);
            // Estimate of an infinite result: a^-s >= 2^1024 (1 - 2^-54)
            final double r = overflowRatio(p[0], p[1]);
            if (r >= 1 - 0x1.0p-54) {
                above++;
            }
            // Far from the threshold: |a^-s / 2^1024 - 1| > 2^-40
            if (!(Math.abs(r - 1) <= 0x1.0p-40)) {
                far++;
            }
        }

        try (PrintStream out = getPrintStream("hzeta_2p1024.txt")) {
            out.println("# zeta(s, a) ~ 2^1024");
            out.println("# Overflow contour for a < 1: a^-s = 2^1024 (zeta = a^-s in double precision)");
            out.printf("# s in [%s, %s]%n", minS, maxS);
            out.printf("# a in [%s, %s]%n", minA, maxA);
            out.println("# Roots of a^-s = 2^1024:");
            out.printf("#   %d with a uniform in bits(a) (solve s)%n", n);
            out.printf("#   %d with a in [0.5, 1) uniform in bits(1 - a) (solve s)%n", n);
            out.printf("#   %d with s uniform in bits(s) (solve a)%n", n);
            out.printf("# Rows: %d (duplicates removed)%n", rows.size());
            out.printf("# Rows estimated above the overflow threshold: %d%n", above);
            out.printf("# Rows far from the threshold (|a^-s / 2^1024 - 1| > 2^-40): %d%n", far);
            rows.forEach(k -> out.printf("%s, %s%n", k[0], k[1]));
        }
    }

    /**
     * Create test data for real {@code s} and {@code a < 1} within the band between two
     * contours {@code zeta(s, a) = 2^b} with {@code b >= 108}.
     *
     * <p>For {@code b >= 108} the contour is {@code a_b(s) = 2^(-b/s)}: the result is
     * {@code zeta(s, a) = a^-s + zeta(s, 1 + a)} with {@code zeta(s, 1 + a) <= 2^52 + 1},
     * which is below {@code 2^-56} relative to {@code a^-s >= 2^108}. For {@code s >= 350}
     * the same holds for any target {@code b >= 0} (single term: the remainder is below
     * {@code 2^-56} relative), so a lower target {@code bu < 108} is allowed when
     * {@code minS >= 350}. So in the band
     * {@code zeta(s, a) = a^-s} in double precision and the contours are computed directly
     * (no contour file is required). The lower bound on {@code a} is the larger target
     * {@code 2^bl}. A band with {@code bl > 1024} contains results that overflow.
     *
     * <p>Samples are uniform in the coordinates (bits(t(s)), bits(t(a))) for the chosen
     * transforms (see {@link Coordinate}): x is uniform in its range and accepted with
     * probability {@code W(x) / Wmax}, where {@code W(x)} is the number of coordinates
     * {@code y} in the band at {@code x}; then y is uniform in the band. {@code Wmax} is the
     * maximum width over a grid of x with a margin, and is checked for every trial. The
     * bounds use {@code Math.pow(2, -b / s)} (about 1 ulp), so samples may be just outside
     * the band; these are valid data (the reference value is computed independently).
     *
     * @param bl Lower bound on a: contour target 2^bl (bl > bu).
     * @param bu Upper bound on a: contour target 2^bu (bu >= 108; or bu >= 0 with minS >= 350).
     * @param samples Number of samples.
     * @param minS Minimum s (ignored if not positive).
     * @param maxS Maximum s (ignored if not positive).
     * @param minA Minimum a (ignored if not positive).
     * @param maxA Maximum a (ignored if not positive; default 1 - 2^-53).
     * @param sc Coordinate for s (VALUE or MINUS_ONE).
     * @param ac Coordinate for a (VALUE or ONE_MINUS).
     */
    @ParameterizedTest
    @CsvSource({
        // a < 1 between the 2^1024 and 2^108 contours: zeta = a^-s (finite).
        // Densities: (s, a), (s, 1-a) with a >= 0.5 (large s), (s-1, a) (pole).
        "1024, 108, 10000, 0, 0, 0, 0, VALUE, VALUE",
        "1024, 108, 10000, 0, 0, 0.5, 0, VALUE, ONE_MINUS",
        "1024, 108, 2500, 0, 0, 0, 0, MINUS_ONE, VALUE",
        // Above the overflow contour: infinite results
        "1100, 1024, 2000, 0, 0, 0, 0, VALUE, VALUE",
        // s > 2^32 (beyond the contour model of testDataWithinDomainReal): zeta = a^-s for
        // any result (single term). Density (s, 1-a) with a >= 0.5.
        "108, 0, 5000, 4294967296, 0, 0.5, 0, VALUE, ONE_MINUS",
    })
    @Disabled("Used to generate test data")
    void testDataWithinPowerBand(int bl, int bu, int samples, double minS, double maxS,
        double minA, double maxA, Coordinate sc, Coordinate ac) throws IOException {
        Assertions.assertTrue(bl > bu && (bu >= 108 || bu >= 0 && minS >= 350),
            "Requires bl > bu >= 108, or bl > bu >= 0 with minS >= 350");
        Assertions.assertNotEquals(Coordinate.ONE_MINUS, sc, "s > 1");
        Assertions.assertNotEquals(Coordinate.MINUS_ONE, ac, "a < 1");
        final double a0 = minA > 0 ? minA : Double.MIN_VALUE;
        final double a1 = maxA > 0 ? maxA : Math.nextDown(1.0);
        // s range: from 1 + 2^-52 to where the lower bound reaches the maximum a
        final double s0 = minS > 0 ? minS : Math.nextUp(1.0);
        final double s1 = maxS > 0 ? maxS : -bl * Math.log(2) / Math.log1p(a1 - 1);
        final long[] xr = sc.range(s0, s1);
        // Width of the band in the coordinate y at the coordinate x: {y0, y1}
        final java.util.function.LongFunction<long[]> band = x -> {
            final double s = sc.toV(x);
            final double lo = Math.max(a0, Math.pow(2, -bl / s));
            final double hi = Math.min(a1, Math.pow(2, -bu / s));
            if (hi < lo) {
                return null;
            }
            return ac == Coordinate.VALUE ?
                new long[] {Double.doubleToRawLongBits(lo), Double.doubleToRawLongBits(hi)} :
                ac.range(lo, hi);
        };
        // Bound on the width from a grid of x (the width is smooth in x)
        long wmax = 0;
        final int grid = 100000;
        for (int i = 0; i <= grid; i++) {
            final long[] r = band.apply(xr[0] + (long) ((double) i / grid * (xr[1] - xr[0])));
            if (r != null) {
                wmax = Math.max(wmax, r[1] - r[0] + 1);
            }
        }
        wmax = (long) (wmax * 1.01) + 2;
        final long bound = wmax;

        final SplittableRandom rng = new SplittableRandom(SEED);
        final ArrayList<double[]> data = new ArrayList<>(samples);
        long trials = 0;
        while (data.size() < samples) {
            trials++;
            final long x = rng.nextLong(xr[0], xr[1] + 1);
            final double s = sc.toV(x);
            final long[] r = band.apply(x);
            if (r == null) {
                continue;
            }
            final long n = r[1] - r[0] + 1;
            if (n <= 0) {
                continue;
            }
            Assertions.assertTrue(n <= bound,
                () -> String.format("Width above the bound: s=%s, n=%d, bound=%d", s, n, bound));
            if (rng.nextDouble() * bound < n) {
                final long y = r[0] + rng.nextLong(n);
                data.add(new double[] {s, ac == Coordinate.VALUE ? Double.longBitsToDouble(y) : ac.toV(y)});
            }
        }
        final double acceptance = (double) samples / trials;

        // Sort by a then s
        data.sort(Comparator.<double[]>comparingDouble(k -> k[1]).thenComparingDouble(k -> k[0]));

        final StringBuilder name = new StringBuilder(64).append("hzeta_rs_domain")
            .append(sc.token("s")).append(ac.token("a"));
        if (minS > 0 || maxS > 0) {
            name.append("_s").append(nameFormat(s0)).append('_').append(maxS > 0 ? nameFormat(s1) : "max");
        }
        if (minA > 0 || maxA > 0) {
            name.append("_a").append(nameFormat(a0)).append('_').append(nameFormat(a1));
        }
        name.append("_2p").append(bl).append("_2p").append(bu).append(".txt");
        try (PrintStream out = getPrintStream(name.toString())) {
            out.printf("# Real s in [%s, %s]%n", s0, s1);
            out.printf("# a in [%s, %s]%n", a0, a1);
            out.printf("# Lower bound for a: a^-s = 2^%d%n", bl);
            out.printf("# Upper bound for a: a^-s = 2^%d%n", bu);
            out.println("# In the band zeta(s, a) = a^-s in double precision");
            out.printf("# Density: uniform in (bits(%s), bits(%s))%n", sc.label("s"), ac.label("a"));
            out.printf("# Width bound: %d; acceptance %.5f%n", bound, acceptance);
            out.printf("# Samples: %d%n", samples);
            data.forEach(k -> out.printf("%s, %s%n", k[0], k[1]));
        }
    }

    /**
     * Compute {@code a^-s / 2^1024} as {@code (a^(-s/2) * 2^-512)^2}. The half power is
     * finite where the result is finite (up to {@code 2^1024 * 2^1024}).
     *
     * @param s Argument s.
     * @param a Argument a (in (0, 1)).
     * @return the ratio
     */
    private static double overflowRatio(double s, double a) {
        final double q = HurwitzZeta.safePow(a, -0.5 * s) * 0x1.0p-512;
        return q * q;
    }

    /**
     * Find {@code a} with {@code a^-s ~ 2^1024}: the closer of the two adjacent doubles
     * that bracket the root (using {@link #overflowRatio(double, double)}, which is
     * decreasing in {@code a}).
     *
     * @param s Argument s.
     * @return a
     */
    private static double overflowRootA(double s) {
        // Initial estimate a = 2^(-1024/s); then walk to the bracket
        double lo = Math.min(Math.nextDown(1.0), Math.pow(2, -1024 / s));
        double rlo = overflowRatio(s, lo);
        int steps = 0;
        // Move down until the ratio is at or above 1
        while (rlo < 1) {
            lo = Math.nextDown(lo);
            rlo = overflowRatio(s, lo);
            Assertions.assertTrue(++steps < 1000, () -> "No bracket for s=" + s);
        }
        // Move up while the next ratio is still at or above 1
        double hi = Math.nextUp(lo);
        double rhi = overflowRatio(s, hi);
        while (rhi >= 1 && hi < 1) {
            lo = hi;
            rlo = rhi;
            hi = Math.nextUp(hi);
            rhi = overflowRatio(s, hi);
            Assertions.assertTrue(++steps < 1000, () -> "No bracket for s=" + s);
        }
        if (hi >= 1) {
            return lo;
        }
        return rlo - 1 <= 1 - rhi ? lo : hi;
    }

    /**
     * Find {@code s} with {@code a^-s ~ 2^1024}: the closer of the two adjacent doubles
     * that bracket the root (using {@link #overflowRatio(double, double)}, which is
     * increasing in {@code s} for {@code a < 1}).
     *
     * @param a Argument a (in (0, 1)).
     * @return s
     */
    private static double overflowRootS(double a) {
        // Initial estimate s = -1024 ln(2) / ln(a); then walk to the bracket
        final double lna = a > 0.5 ? Math.log1p(a - 1) : Math.log(a);
        double hi = Math.max(Math.nextUp(1.0), -1024 * Math.log(2) / lna);
        double rhi = overflowRatio(hi, a);
        int steps = 0;
        // Move up until the ratio is at or above 1
        while (rhi < 1) {
            hi = Math.nextUp(hi);
            rhi = overflowRatio(hi, a);
            Assertions.assertTrue(++steps < 1000, () -> "No bracket for a=" + a);
        }
        // Move down while the previous ratio is still at or above 1
        double lo = Math.nextDown(hi);
        double rlo = overflowRatio(lo, a);
        while (rlo >= 1 && lo > 1) {
            hi = lo;
            rhi = rlo;
            lo = Math.nextDown(lo);
            rlo = overflowRatio(lo, a);
            Assertions.assertTrue(++steps < 1000, () -> "No bracket for a=" + a);
        }
        if (lo <= 1) {
            return hi;
        }
        return rhi - 1 <= 1 - rlo ? hi : lo;
    }

    /** Upper limit of s for a real s contour. Above this one ulp of a changes zeta(s, a)
     * by more than ~1e-6 relative (s * 2^-52), so a contour node cannot be validated. */
    private static final double CONTOUR_MAX_S = 0x1.0p32;

    /**
     * Create a contour {@code a_b(s)} of the zeta function {@code zeta(s, a) = 2^b} for
     * real {@code s} as a piecewise quadratic function of {@code bits(s)}.
     *
     * <p>Zeta is strictly decreasing in {@code a} for any {@code s > 1}, so for each
     * {@code s} the value {@code a_b(s)} is unique. It is found by bisection on the
     * bits of {@code a} using the scaled test implementation (any target 2^b with
     * {@code -1075 <= b < 918}). Values of {@code a} above {@code MAX_VALUE} are clipped to
     * {@code MAX_VALUE}. The contour must be monotonic in {@code s}.
     *
     * <p>The coordinates are {@code x = bits(s)} and {@code y = bits(a)}. The function
     * {@code y(x)} has slope discontinuities where {@code s} or {@code a} is a power of 2
     * (bits are linear within a binade), and where the contour is clipped. These are
     * forced breakpoints. Between breakpoints the interval is subdivided until a quadratic
     * through the ends and midpoint predicts the contour at the quarter points within a
     * relative tolerance. The tolerance is relative to the distance from {@code a = 1} in
     * doubles; {@code a = 1} is within any band of contours with
     * {@code b <= 0 <= 52 < b'} as {@code 1 <= zeta(s, 1) <= 2^52}.
     *
     * <p>The rows (s, a) are written sorted by {@code s} as: end, mid, end, mid, ..., end.
     * Each (end, mid, end) triple defines one quadratic piece. The rows are recorded to
     * file for independent evaluation.
     *
     * @param b Contour target 2^b.
     * @param tol Relative tolerance for the quadratic interpolation.
     * @param maxDepth Maximum depth of the subdivision.
     */
    @ParameterizedTest
    @CsvSource({
        // Upper bound on a: zeta(s, a) >= 2^-1075 is a non-zero double result
        "-1075, 1e-6, 30",
        // Lower bound on a < 1: above 2^108 zeta(s, a) = a^-s in double-double precision
        "108, 1e-6, 30",
    })
    @Disabled("Used to generate test data")
    void testDataContour(int b, double tol, int maxDepth) throws IOException {
        Assertions.assertTrue(-1075 <= b && b < 918, "Target outside the scaled range");
        final ContourBuilder builder = new ContourBuilder(b, tol, maxDepth);
        builder.build(Math.nextUp(1.0), CONTOUR_MAX_S);

        try (PrintStream out = getPrintStream(String.format("hzeta_rs_2p%d.txt", b))) {
            out.printf("# zeta(s, a) ~ 2^%d%n", b);
            out.printf("# Piecewise quadratic contour a_b(s) for real s in [%s, %s]%n",
                Math.nextUp(1.0), CONTOUR_MAX_S);
            out.println("# Rows sorted by s: end, mid, end, ..., end. Each (end, mid, end) is a piece.");
            out.println("# Rows with a = MAX_VALUE are clipped (zeta(s, MAX_VALUE) > 2^b).");
            builder.write(out);
        }
    }

    /**
     * Build an approximation of the contour {@code zeta(s, a) = 2^b} for real {@code s}:
     * a piecewise quadratic {@code a_b(s)} that gives, for any {@code s} in the range, the
     * value {@code a} where {@code zeta(s, a) ~ 2^b}. The contour is a function of {@code s}
     * as zeta is strictly decreasing in {@code a} for {@code s > 1}.
     *
     * <p>The coordinates are {@code x = bits(s)} and {@code y = bits(a) - bits(1)} (the
     * distance from {@code a = 1} in doubles). Each piece is the quadratic through the
     * nodes (end, mid, end); each node is a root of {@code zeta(s, a) = 2^b} to 1 ulp in
     * {@code a}. A piece is accepted when the quadratic predicts the nodes at the quarter
     * points within a relative tolerance of the distance from {@code a = 1}. Otherwise the
     * interval of {@code s} is split until the tolerance is achieved or the maximum depth is
     * reached (the number of pieces at the maximum depth is reported).
     *
     * <p>The tolerance is on the position of the contour, not on the value of zeta. It
     * bounds the fraction of a band between two contours that is misplaced when sampling
     * uniformly in the doubles. Zeta is sensitive to {@code a}, so {@code zeta(s, a)} on the
     * quadratic deviates from {@code 2^b} by more than the tolerance (with a tolerance of
     * 1e-6 the maximum relative deviation was measured as ~1e-4 for {@code 2^-1075} and
     * ~2e-5 for {@code 2^108}).
     *
     * <p>Where {@code a_b(s) > MAX_VALUE} the contour is clipped to {@code MAX_VALUE}.
     *
     * <p>Important: the nodes are points (s, a) with {@code zeta(s, a) ~ 2^b} found using the
     * test implementation of zeta. They must be evaluated independently using a reference
     * implementation of the zeta function, and validated as close to {@code 2^b}, before
     * use. The validated contour can then be used to sample the domain of the zeta function
     * bounded by the contour, i.e. points where the result is approximately above or below
     * {@code 2^b}.
     *
     * @see #testDataContour(int, double, int)
     */
    private static final class ContourBuilder {
        /** Bits of 1.0: origin for the y coordinate. */
        private static final long ONE = Double.doubleToRawLongBits(1.0);
        /** Exponent class of a clipped value. */
        private static final int CLIP = Double.MAX_EXPONENT + 1;

        /** Scaled zeta function. */
        private final DoubleBinaryOperator zeta;
        /** Scaled target. */
        private final double t;
        /** Contour target 2^b. */
        private final int b;
        /** Relative tolerance. */
        private final double tol;
        /** Maximum depth. */
        private final int maxDepth;
        /** Rows (s, a) sorted by s: end, mid, end, ..., end. */
        private final ArrayList<double[]> rows = new ArrayList<>();
        /** Number of breakpoints at s = 2^k. */
        private int breakS;
        /** Number of breakpoints at a = 2^k. */
        private int breakA;
        /** Number of breakpoints at the clip value. */
        private int breakClip;
        /** Number of breakpoints removed as too close to the previous breakpoint. */
        private int merged;
        /** Maximum relative error at the quarter points of the accepted pieces. */
        private double maxErr;
        /** Maximum depth reached. */
        private int depth;
        /** Number of subdivisions stopped at the maximum depth. */
        private int maxDepthCount;
        /** Number of zeta evaluations. */
        private long evaluations;

        /**
         * @param b Contour target 2^b.
         * @param tol Relative tolerance.
         * @param maxDepth Maximum depth.
         */
        ContourBuilder(int b, double tol, int maxDepth) {
            // Scaling by 2^106 allows a target down to 2^-1075 with a normal number
            final Context context = Context.DOUBLE_REF.addOptions(Context.SCALED_RESULT);
            this.zeta = (s, a) -> {
                evaluations++;
                return HurwitzZetaTest.zeta(s, a, context);
            };
            this.t = Math.scalb(1.0, b + 106);
            this.b = b;
            this.tol = tol;
            this.maxDepth = maxDepth;
        }

        /**
         * Build the contour for s in [s0, s1].
         *
         * @param s0 Lower bound.
         * @param s1 Upper bound.
         */
        void build(double s0, double s1) {
            // Breakpoints in x = bits(s), sorted
            final long x0 = Double.doubleToRawLongBits(s0);
            final long x1 = Double.doubleToRawLongBits(s1);
            final TreeSet<Long> breaks = new TreeSet<>();
            breaks.add(x0);
            breaks.add(x1);
            // s = 2^k
            // Count only new breakpoints (s1 may be a power of 2)
            for (int k = Math.getExponent(s0) + 1; k <= Math.getExponent(s1); k++) {
                if (breaks.add(Double.doubleToRawLongBits(Math.scalb(1.0, k)))) {
                    breakS++;
                }
            }
            // a = 2^k (or the clip value) between the classes at the ends.
            // This assumes the contour is monotonic (checked at the end).
            final int c0 = exponentClass(solveA(s0));
            final int c1 = exponentClass(solveA(s1));
            for (int k = Math.min(c0, c1) + 1; k <= Math.max(c0, c1); k++) {
                final double a = k == CLIP ? Double.MAX_VALUE : Math.scalb(1.0, k);
                if (breaks.add(solveS(a, x0, x1))) {
                    if (k == CLIP) {
                        breakClip++;
                    } else {
                        breakA++;
                    }
                }
            }

            // Merge breakpoints too close to subdivide (the kink is then inside a piece).
            // The end points are kept.
            final long[] xs = breaks.stream().mapToLong(Long::longValue).toArray();
            int n = 1;
            for (int i = 1; i < xs.length; i++) {
                if (xs[i] - xs[n - 1] < 4) {
                    if (i == xs.length - 1) {
                        // Keep the end point
                        xs[n - 1] = xs[i];
                    }
                    continue;
                }
                xs[n++] = xs[i];
            }
            merged = xs.length - n;

            // Subdivide each interval between breakpoints
            rows.add(node(xs[0]));
            for (int i = 1; i < n; i++) {
                final long xa = xs[i - 1];
                final long xb = xs[i];
                // Midpoint of non-negative values: the unsigned shift is exact (sum < 2^64)
                final long xm = (xa + xb) >>> 1;
                refine(rows.get(rows.size() - 1), node(xm), node(xb), 1);
            }

            // Check the contour is monotonic. If the ends are equal it must be constant.
            final int sign = Double.compare(rows.get(rows.size() - 1)[1], rows.get(0)[1]);
            for (int i = 1; i < rows.size(); i++) {
                final double[] p = rows.get(i - 1);
                final double[] q = rows.get(i);
                // Distinct s is required: a piece with equal s is not a quadratic
                Assertions.assertTrue(p[0] < q[0], "s not strictly increasing");
                final int c = Double.compare(q[1], p[1]);
                Assertions.assertTrue(sign == 0 ? c == 0 : c * sign >= 0,
                    () -> "Contour not monotonic: " + Arrays.toString(p) + " " + Arrays.toString(q));
            }
        }

        /**
         * Write the summary as comment lines, then the rows.
         *
         * @param out Output.
         */
        void write(PrintStream out) {
            out.printf("# Breakpoints: s = 2^k %d; a = 2^k %d; clip %d; merged %d%n",
                breakS, breakA, breakClip, merged);
            out.printf("# Tolerance: %s (quarter points, relative to the distance from a = 1 in doubles)%n", tol);
            out.printf("# Max relative interpolation error at the quarter points: %.5g%n", maxErr);
            out.printf("# Pieces: %d (max depth %d / %d; pieces at the max depth %d)%n",
                (rows.size() - 1) / 2, depth, maxDepth, maxDepthCount);
            out.printf("# Zeta evaluations: %d%n", evaluations);
            rows.forEach(k -> out.printf("%s, %s%n", k[0], k[1]));
        }

        /**
         * Refine the interval with nodes (end, mid, end). The left end is already in the rows.
         * Adds the mid and right end of each accepted piece to the rows.
         *
         * @param p0 Left node (s, a).
         * @param pm Middle node.
         * @param p1 Right node.
         * @param level Depth.
         */
        private void refine(double[] p0, double[] pm, double[] p1, int level) {
            depth = Math.max(depth, level);
            final long x0 = bits(p0[0]);
            final long xm = bits(pm[0]);
            final long x1 = bits(p1[0]);
            if (xm - x0 < 2 || x1 - xm < 2) {
                // Cannot subdivide
                rows.add(pm);
                rows.add(p1);
                return;
            }
            final double[] pl = node((x0 + xm) >>> 1);
            final double[] pr = node((xm + x1) >>> 1);
            // Interpolation error at the quarter points, relative to the distance from a = 1
            final double el = Math.abs(quadratic(p0, pm, p1, bits(pl[0])) - y(pl));
            final double er = Math.abs(quadratic(p0, pm, p1, bits(pr[0])) - y(pr));
            final double scale = Stream.of(p0, pl, pm, pr, p1)
                .mapToDouble(p -> Math.abs(y(p))).min().getAsDouble();
            final double err = Math.max(el, er) / scale;
            if (err <= tol || level >= maxDepth) {
                if (err > tol) {
                    maxDepthCount++;
                }
                // Accept as two pieces: (p0, pl, pm), (pm, pr, p1)
                maxErr = Math.max(maxErr, err);
                rows.add(pl);
                rows.add(pm);
                rows.add(pr);
                rows.add(p1);
                return;
            }
            refine(p0, pl, pm, level + 1);
            refine(pm, pr, p1, level + 1);
        }

        /**
         * Create the node (s, a_b(s)) at x = bits(s).
         *
         * @param x Bits of s.
         * @return the node
         */
        private double[] node(long x) {
            final double s = Double.longBitsToDouble(x);
            return new double[] {s, solveA(s)};
        }

        /**
         * Solve zeta(s, a) = 2^b for a by bisection on the bits of a.
         * Returns the double closest to the target of the two that bracket it.
         * Returns MAX_VALUE if zeta(s, MAX_VALUE) is above the target.
         *
         * <p>Bisection on the bits is used in preference to the {@link BrentSolver}:
         * <ul>
         * <li>The bracket spans many orders of magnitude (a from ~2^-108 to MAX_VALUE).
         * Bisection on the bits is a bisection of log(a) and takes at most 64 steps. The
         * Brent bisection step halves the linear interval and the interpolation steps
         * are poor as zeta is close to a power law in a.
         * <li>The result is one of the two adjacent doubles that bracket the root. The Brent
         * solver stops with a bracket up to 2 ulp wide (its minimum tolerance is ulp(b)).
         * <li>Only the sign of zeta - 2^b is used. Near the root the difference is at the
         * level of the rounding error in zeta, which makes interpolation unreliable.
         * </ul>
         * <p>The cost is at most 64 zeta evaluations per root. A faster solver would make no
         * practical difference to a data generator.
         *
         * @param s Argument s.
         * @return a
         */
        double solveA(double s) {
            // g(a) = zeta(s, a) - t is decreasing in a
            final double gMax = zeta.applyAsDouble(s, Double.MAX_VALUE) - t;
            if (gMax >= 0) {
                return Double.MAX_VALUE;
            }
            // Lower bound: zeta(s, a) > a^-s >= 2^b with a = 2^(-b/s) (with a margin)
            long lo = b < 0 ? ONE : bits(Math.pow(2, (double) -b / s) * (1 - 0x1.0p-20));
            long hi = bits(Double.MAX_VALUE);
            double gLo = zeta.applyAsDouble(s, Double.longBitsToDouble(lo)) - t;
            double gHi = gMax;
            Assertions.assertTrue(gLo >= 0, () -> "Lower bound not above the target: s=" + s);
            while (hi - lo > 1) {
                final long mid = (lo + hi) >>> 1;
                final double g = zeta.applyAsDouble(s, Double.longBitsToDouble(mid)) - t;
                if (g >= 0) {
                    lo = mid;
                    gLo = g;
                } else {
                    hi = mid;
                    gHi = g;
                }
            }
            return Double.longBitsToDouble(gLo <= -gHi ? lo : hi);
        }

        /**
         * Solve zeta(s, a) = 2^b for s in bits [x0, x1] by bisection on the bits of s.
         * The function must change sign once in the interval. Returns the bits of the
         * lower of the two adjacent doubles that bracket the root.
         *
         * <p>Bisection on the bits is used in preference to the {@link BrentSolver} for the
         * reasons given in {@link #solveA(double)}: the bracket spans many orders of
         * magnitude (s - 1 from 2^-52 to 2^32); the result is within 1 ulp of the root;
         * and only the sign of zeta - 2^b is used.
         *
         * @param a Argument a.
         * @param x0 Lower bound for the bits of s.
         * @param x1 Upper bound for the bits of s.
         * @return bits of s
         */
        long solveS(double a, long x0, long x1) {
            long lo = x0;
            long hi = x1;
            final boolean signLo = zeta.applyAsDouble(Double.longBitsToDouble(lo), a) >= t;
            final boolean signHi = zeta.applyAsDouble(Double.longBitsToDouble(hi), a) >= t;
            Assertions.assertNotEquals(signLo, signHi, () -> "No sign change for a=" + a);
            while (hi - lo > 1) {
                final long mid = (lo + hi) >>> 1;
                if ((zeta.applyAsDouble(Double.longBitsToDouble(mid), a) >= t) == signLo) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            return lo;
        }

        /**
         * Evaluate the quadratic through the nodes (x_i, y_i), i = 0, 1, 2, at the point x.
         * A node (s, a) has the coordinates {@code x = bits(s)} and
         * {@code y = bits(a) - bits(1)}.
         *
         * <p>This is the interpolation model of a contour piece (end, mid, end). It decides
         * the subdivision of the contour; the sampler must use the same model to reconstruct
         * the contour from the nodes.
         *
         * <p>The point x is expected to be within [x_0, x_2]. Outside this range the result
         * is an extrapolation.
         *
         * @param p0 Node 0 (s, a).
         * @param p1 Node 1 (s, a).
         * @param p2 Node 2 (s, a).
         * @param x Bits of s.
         * @return y (not rounded to an integer)
         */
        private static double quadratic(double[] p0, double[] p1, double[] p2, long x) {
            return PiecewiseContour.quadratic(bits(p0[0]), y(p0), bits(p1[0]), y(p1),
                bits(p2[0]), y(p2), x);
        }

        /**
         * Get the y coordinate of the node relative to a = 1.
         *
         * @param p Node (s, a).
         * @return bits(a) - bits(1)
         */
        private static double y(double[] p) {
            return bits(p[1]) - ONE;
        }

        /**
         * Get the bits of a positive double.
         *
         * @param x Value.
         * @return the bits
         */
        private static long bits(double x) {
            return Double.doubleToRawLongBits(x);
        }

        /**
         * Get the exponent class: the exponent, or CLIP for MAX_VALUE.
         *
         * @param a Value.
         * @return the class
         */
        private static int exponentClass(double a) {
            return a == Double.MAX_VALUE ? CLIP : Math.getExponent(a);
        }
    }

    /**
     * Test the loader of a piecewise quadratic contour.
     *
     * <p>The contour model must reproduce the nodes, and the interpolated {@code a} must
     * be finite and positive across the range of {@code s}. A contour loaded with the
     * wrong target must fail.
     *
     * @param filename Contour file.
     * @param b Contour target 2^b.
     * @param eps Relative tolerance for the contour value.
     * @param pieces Expected number of pieces.
     * @param clipped Expected number of clipped nodes.
     */
    @ParameterizedTest
    @CsvSource({
        "hzeta_rs_2p-1075.csv, -1075, 1e-6, 8490, 9",
        "hzeta_rs_2p108.csv, 108, 1e-6, 3056, 0",
    })
    void testPiecewiseContour(String filename, int b, double eps, int pieces, int clipped) {
        final PiecewiseContour c = PiecewiseContour.load(filename, b, eps);
        Assertions.assertEquals(b, c.target());
        Assertions.assertEquals(pieces, c.pieces(), "pieces");
        Assertions.assertEquals(clipped, c.clipped(), "clipped");
        Assertions.assertTrue(c.maxDeviation() <= eps, "max deviation");

        // The contour is exact at the nodes. The quadratic of each piece evaluated at
        // its nodes has a rounding error of a few ulp of y (relative ~2^-50).
        for (int i = 0; i < c.size(); i++) {
            final double s = Double.longBitsToDouble(c.nodeX(i));
            Assertions.assertEquals(c.nodeA(i), c.a(s), "Node a");
            Assertions.assertEquals(c.nodeY(i), c.y(s), "Node y");
        }
        for (int j = 0; j < c.pieces(); j++) {
            final int k = 2 * j;
            for (int i = k; i <= k + 2; i++) {
                final double y = PiecewiseContour.quadratic(c.nodeX(k), c.nodeY(k),
                    c.nodeX(k + 1), c.nodeY(k + 1), c.nodeX(k + 2), c.nodeY(k + 2), c.nodeX(i));
                final int ii = i;
                TestUtils.assertEquals(c.nodeY(i), y, 4, null, () -> "Quadratic at node " + ii);
            }
        }

        // Interpolated a is a finite positive double for s across the range,
        // including within the clipped region (y ~ 2^62 is not exact as a double)
        final SplittableRandom rng = new SplittableRandom(SEED);
        final long x0 = c.nodeX(0);
        final long x1 = c.nodeX(c.size() - 1);
        for (int i = 0; i < 100000; i++) {
            final double s = Double.longBitsToDouble(rng.nextLong(x0, x1 + 1));
            final double a = c.a(s);
            Assertions.assertTrue(a > 0 && a <= Double.MAX_VALUE, () -> "s=" + s + ", a=" + a);
        }

        // Outside the range of s
        Assertions.assertThrows(IllegalArgumentException.class,
            () -> c.y(Math.nextDown(c.minS())));
        Assertions.assertThrows(IllegalArgumentException.class,
            () -> c.y(Math.nextUp(c.maxS())));

        // Wrong target
        Assertions.assertThrows(AssertionError.class,
            () -> PiecewiseContour.load(filename, b + 1, eps));
    }

    /**
     * A piecewise quadratic contour {@code a_b(s)} of the zeta function
     * {@code zeta(s, a) = 2^b} for real {@code s}.
     *
     * <p>The contour is loaded from a file of rows {@code (s, a, zeta)} created by
     * {@link #testDataContour(int, double, int)} and evaluated with an independent zeta
     * implementation. The rows are sorted by {@code s} as: end, mid, end, ..., end. Each
     * (end, mid, end) triple defines one piece: the quadratic through the nodes in the
     * coordinates {@code x = bits(s)} and {@code y = bits(a) - bits(1)}. The midpoint need
     * not be at the centre of the piece.
     *
     * <p>This is the interpolation model used by {@link ContourBuilder} to subdivide the
     * contour, so the contour is reconstructed with the tolerance used to create it.
     *
     * <p>Note: {@code y} is a double. Its resolution is 2^10 doubles of {@code a} for
     * {@code a} close to {@code MAX_VALUE} ({@code |y| ~ 2^62}). An interpolated
     * {@code y} is clamped to the bits of the positive finite doubles after rounding
     * to an integer.
     */
    private static final class PiecewiseContour {
        /** Bits of 1.0: origin for the y coordinate. */
        private static final long ONE = Double.doubleToRawLongBits(1.0);
        /** Minimum y: bits(MIN_VALUE) - bits(1). */
        private static final long Y_MIN = Double.doubleToRawLongBits(Double.MIN_VALUE) - ONE;
        /** Maximum y: bits(MAX_VALUE) - bits(1). */
        private static final long Y_MAX = Double.doubleToRawLongBits(Double.MAX_VALUE) - ONE;

        /** Contour target 2^b. */
        private final int b;
        /** Node values s. */
        private final double[] s;
        /** Node values a. */
        private final double[] a;
        /** Node coordinates x = bits(s). */
        private final long[] x;
        /** Node coordinates y = bits(a) - bits(1). */
        private final double[] y;
        /** Number of clipped nodes (a = MAX_VALUE). */
        private final int clipped;
        /** Maximum relative deviation of the unclipped node values from the target. */
        private final double maxDeviation;

        /**
         * @param b Contour target 2^b.
         * @param s Node values s.
         * @param a Node values a.
         * @param clipped Number of clipped nodes.
         * @param maxDeviation Maximum relative deviation from the target.
         */
        private PiecewiseContour(int b, double[] s, double[] a, int clipped, double maxDeviation) {
            this.b = b;
            this.s = s;
            this.a = a;
            this.x = Arrays.stream(s).mapToLong(Double::doubleToRawLongBits).toArray();
            this.y = Arrays.stream(a).map(v -> Double.doubleToRawLongBits(v) - ONE).toArray();
            this.clipped = clipped;
            this.maxDeviation = maxDeviation;
        }

        /**
         * Load the contour {@code zeta(s, a) = 2^b} from a resource file of rows
         * {@code (s, a, zeta)}.
         *
         * <p>The file must define at least one piece: an odd number of rows (at least 3),
         * with {@code s > 1} strictly increasing and finite positive {@code a}; the contour
         * must be monotonic in {@code s}. Every node must be within a relative {@code eps}
         * of the target. A clipped node ({@code a = MAX_VALUE}) need only have a value
         * above the target: the root is beyond the largest double. A node cannot be
         * dropped as this would break the pieces.
         *
         * @param filename Resource file.
         * @param b Contour target 2^b.
         * @param eps Relative tolerance for the contour value.
         * @return the contour
         */
        static PiecewiseContour load(String filename, int b, double eps) {
            final BigDecimal t = b < 0 ?
                BigDecimal.ONE.divide(new BigDecimal(BigInteger.ONE.shiftLeft(-b))) :
                new BigDecimal(BigInteger.ONE.shiftLeft(b));
            final ArrayList<double[]> rows = new ArrayList<>();
            int clipped = 0;
            double maxD = 0;
            try (DataReader in = new DataReader(filename)) {
                while (in.next()) {
                    final double s = in.getDouble(0);
                    final double a = in.getDouble(1);
                    final String row = Arrays.toString(in.getFields());
                    Assertions.assertTrue(s > 1 && s < Double.POSITIVE_INFINITY, () -> "Invalid s: " + row);
                    Assertions.assertTrue(a > 0 && a <= Double.MAX_VALUE, () -> "Invalid a: " + row);
                    if (!rows.isEmpty()) {
                        Assertions.assertTrue(rows.get(rows.size() - 1)[0] < s,
                            () -> "s not strictly increasing: " + row);
                    }
                    // Relative deviation from the target: (z - t) / t = z / t - 1
                    final double d = in.getBigDecimal(2).divide(t, MathContext.DECIMAL64).doubleValue() - 1;
                    if (a == Double.MAX_VALUE) {
                        Assertions.assertTrue(d >= -eps,
                            () -> "Clipped contour value below the target 2^" + b + ": " + row);
                        clipped++;
                    } else {
                        Assertions.assertTrue(Math.abs(d) <= eps,
                            () -> "Contour value not at target 2^" + b + ": " + row);
                        maxD = Math.max(maxD, Math.abs(d));
                    }
                    rows.add(new double[] {s, a});
                }
            } catch (final IOException ex) {
                Assertions.fail("Failed to load data: " + filename, ex);
            }
            final int n = rows.size();
            Assertions.assertTrue(n >= 3 && (n & 1) == 1,
                () -> "Rows must be (end, mid, end, ..., end): " + n + " in " + filename);
            final double[] s = rows.stream().mapToDouble(r -> r[0]).toArray();
            final double[] a = rows.stream().mapToDouble(r -> r[1]).toArray();
            // Monotonic. If the ends are equal it must be constant.
            final int sign = Double.compare(a[n - 1], a[0]);
            for (int i = 1; i < n; i++) {
                final int c = Double.compare(a[i], a[i - 1]);
                final int ii = i;
                Assertions.assertTrue(sign == 0 ? c == 0 : c * sign >= 0,
                    () -> "Contour not monotonic at s=" + s[ii] + " in " + filename);
            }
            return new PiecewiseContour(b, s, a, clipped, maxD);
        }

        /**
         * @return the contour target b (2^b)
         */
        int target() {
            return b;
        }

        /**
         * @return the number of nodes
         */
        int size() {
            return s.length;
        }

        /**
         * @return the number of pieces
         */
        int pieces() {
            return s.length >> 1;
        }

        /**
         * @return the number of clipped nodes (a = MAX_VALUE)
         */
        int clipped() {
            return clipped;
        }

        /**
         * @return the maximum relative deviation of the unclipped node values from the target
         */
        double maxDeviation() {
            return maxDeviation;
        }

        /**
         * @return the minimum s
         */
        double minS() {
            return s[0];
        }

        /**
         * @return the maximum s
         */
        double maxS() {
            return s[s.length - 1];
        }

        /**
         * Get the node coordinate x = bits(s). Nodes of piece {@code j} are
         * {@code 2j, 2j+1, 2j+2}.
         *
         * @param i Node index.
         * @return x
         */
        long nodeX(int i) {
            return x[i];
        }

        /**
         * Get the node coordinate y = bits(a) - bits(1).
         *
         * @param i Node index.
         * @return y
         */
        double nodeY(int i) {
            return y[i];
        }

        /**
         * Get the node value a.
         *
         * @param i Node index.
         * @return a
         */
        double nodeA(int i) {
            return a[i];
        }

        /**
         * Get the index of the piece containing x. A node shared by two pieces is in
         * the piece to its right (the last node is in the last piece).
         *
         * @param xs Bits of s.
         * @return the piece index
         * @throws IllegalArgumentException if x is outside the range of the contour
         */
        int piece(long xs) {
            if (xs < x[0] || xs > x[x.length - 1]) {
                throw new IllegalArgumentException("s outside the contour: " + Double.longBitsToDouble(xs));
            }
            final int i = Arrays.binarySearch(x, xs);
            // Index of the node at or below x
            final int k = i >= 0 ? i : -i - 2;
            return Math.min(k >> 1, pieces() - 1);
        }

        /**
         * Evaluate the contour model at x. The result is not rounded or clamped.
         * At a node the result is the node y; otherwise the quadratic of the piece.
         *
         * @param xs Bits of s.
         * @return y
         * @throws IllegalArgumentException if x is outside the range of the contour
         */
        double y(long xs) {
            final int i = node(xs);
            if (i >= 0) {
                return y[i];
            }
            final int k = piece(xs) << 1;
            return quadratic(x[k], y[k], x[k + 1], y[k + 1], x[k + 2], y[k + 2], xs);
        }

        /**
         * Get the index of the node at x.
         *
         * @param xs Bits of s.
         * @return the node index, or a negative value if x is not a node
         */
        private int node(long xs) {
            return Arrays.binarySearch(x, xs);
        }

        /**
         * Evaluate the contour model at s.
         *
         * @param v Value s.
         * @return y
         * @throws IllegalArgumentException if s is outside the range of the contour
         */
        double y(double v) {
            return y(Double.doubleToRawLongBits(v));
        }

        /**
         * Evaluate the contour {@code a_b(s)}: the node a at a node; otherwise the
         * model y rounded to the nearest integer and clamped to the positive finite doubles.
         *
         * @param v Value s.
         * @return a
         * @throws IllegalArgumentException if s is outside the range of the contour
         */
        double a(double v) {
            final long xs = Double.doubleToRawLongBits(v);
            final int i = node(xs);
            if (i >= 0) {
                return a[i];
            }
            return Double.longBitsToDouble(clamp(Math.round(y(xs))) + ONE);
        }

        /**
         * Get the coefficients of the quadratic of a piece about the point p:
         * {@code q(x) ~ q(p) + S (x - p) + A (x - p)^2}.
         *
         * <p>This is used to locate the extremes of the quadratic (or of a difference of
         * quadratics) within an interval. The quadratic is not evaluated with these
         * coefficients.
         *
         * @param j Piece index.
         * @param p Reference point x.
         * @return {A, S}
         */
        double[] coefficients(int j, long p) {
            final int k = j << 1;
            final double u1 = x[k + 1] - x[k];
            final double u2 = x[k + 2] - x[k];
            // Newton divided differences: q = y0 + d1 v + A v (v - u1), v = x - x0
            final double d1 = (y[k + 1] - y[k]) / u1;
            final double d2 = (y[k + 2] - y[k + 1]) / (u2 - u1);
            final double a2 = (d2 - d1) / u2;
            // q'(v) = d1 + A (2v - u1)
            final double v = p - x[k];
            return new double[] {a2, d1 + a2 * (2 * v - u1)};
        }

        /**
         * Convert a value a to the y coordinate.
         *
         * @param v Value a.
         * @return bits(a) - bits(1)
         */
        static long toY(double v) {
            return Double.doubleToRawLongBits(v) - ONE;
        }

        /**
         * Convert a y coordinate to the value a.
         *
         * @param v Value y.
         * @return a
         */
        static double toA(long v) {
            return Double.longBitsToDouble(v + ONE);
        }

        /**
         * Clamp y to the positive finite doubles: [bits(MIN_VALUE), bits(MAX_VALUE)] - bits(1).
         *
         * @param v Value y.
         * @return the clamped y
         */
        static long clamp(long v) {
            return Math.min(Y_MAX, Math.max(Y_MIN, v));
        }

        /**
         * Evaluate the quadratic through the nodes (x_i, y_i), i = 0, 1, 2, at the point x.
         *
         * <p>This is the interpolation model of a contour piece (end, mid, end) used to
         * create (see {@link ContourBuilder}) and reconstruct a contour.
         *
         * <p>The point x is expected to be within [x_0, x_2]. Outside this range the result
         * is an extrapolation.
         *
         * @param x0 Node 0 x.
         * @param y0 Node 0 y.
         * @param x1 Node 1 x.
         * @param y1 Node 1 y.
         * @param x2 Node 2 x.
         * @param y2 Node 2 y.
         * @param x Point x.
         * @return y (not rounded to an integer)
         */
        static double quadratic(long x0, double y0, long x1, double y1, long x2, double y2, long x) {
            // Coordinates relative to x0 to retain precision
            final double u1 = x1 - x0;
            final double u2 = x2 - x0;
            final double u = x - x0;
            // Lagrange form
            return y0 * (u - u1) * (u - u2) / (u1 * u2) +
                   y1 * u * (u - u2) / (u1 * (u1 - u2)) +
                   y2 * u * (u - u1) / (u2 * (u2 - u1));
        }
    }

    /**
     * Coordinate for sampling a variable {@code v}: a monotonic transform {@code t(v)}
     * sampled uniformly in {@code bits(t)}. A transform relative to 1 spreads out the
     * region close to {@code v = 1}.
     */
    enum Coordinate {
        /** {@code t = v}. */
        VALUE(v -> v, t -> t, false, "%s", ""),
        /** {@code t = v - 1} (requires {@code v >= 1}). */
        MINUS_ONE(v -> v - 1, t -> 1 + t, false, "%s-1", "_%sm1"),
        /** {@code t = 1 - v} (requires {@code v <= 1}). */
        ONE_MINUS(v -> 1 - v, t -> 1 - t, true, "1-%s", "_1m%s");

        /** Transform t(v). */
        private final DoubleUnaryOperator forward;
        /** Inverse v(t). */
        private final DoubleUnaryOperator inverse;
        /** Set to true if the transform is decreasing. */
        private final boolean decreasing;
        /** Format for the label of the variable. */
        private final String label;
        /** Format for the file name token of the variable. */
        private final String token;

        /**
         * @param forward Transform t(v).
         * @param inverse Inverse v(t).
         * @param decreasing Set to true if the transform is decreasing.
         * @param label Format for the label of the variable.
         * @param token Format for the file name token of the variable.
         */
        Coordinate(DoubleUnaryOperator forward, DoubleUnaryOperator inverse, boolean decreasing,
                   String label, String token) {
            this.forward = forward;
            this.inverse = inverse;
            this.decreasing = decreasing;
            this.label = label;
            this.token = token;
        }

        /**
         * Get the coordinate bits(t(v)).
         *
         * @param v Value.
         * @return the coordinate
         */
        long toX(double v) {
            return Double.doubleToRawLongBits(forward.applyAsDouble(v));
        }

        /**
         * Get the value v(t) from the coordinate bits(t). The value is rounded.
         *
         * @param x Coordinate.
         * @return the value
         */
        double toV(long x) {
            return inverse.applyAsDouble(Double.longBitsToDouble(x));
        }

        /**
         * Get the range of the coordinate for the values in [v0, v1]. The range is limited
         * so that {@code toV} is positive.
         *
         * @param v0 Lower value.
         * @param v1 Upper value.
         * @return the range {lower, upper}
         */
        long[] range(double v0, double v1) {
            long t0 = toX(v0);
            long t1 = toX(v1);
            if (decreasing) {
                final long tmp = t0;
                t0 = t1;
                t1 = tmp;
            }
            if (this == ONE_MINUS) {
                // v = 1 - t > 0: t < 1
                t1 = Math.min(t1, Double.doubleToRawLongBits(Math.nextDown(1.0)));
            }
            return new long[] {t0, t1};
        }

        /**
         * @param name Variable name.
         * @return the label, e.g. "s-1"
         */
        String label(String name) {
            return String.format(label, name);
        }

        /**
         * @param name Variable name.
         * @return the file name token, e.g. "_sm1" (empty for the value)
         */
        String token(String name) {
            return String.format(token, name);
        }
    }

    /**
     * Create test data for real {@code s} within the domain bounded by two contours of
     * the zeta function.
     *
     * <p>The contours {@code a_b(s)} are piecewise quadratic functions of {@code bits(s)}
     * created by {@link #testDataContour(int, double, int)}, evaluated with an independent
     * zeta implementation, and loaded with {@link PiecewiseContour#load(String, int, double)}.
     * Zeta is decreasing in {@code a}, so the contour {@code 2^bl} is the lower bound on
     * {@code a} and the contour {@code 2^bu} the upper bound ({@code bl > bu}). A contour file
     * may be omitted (empty) and the bound is then {@code minA} or {@code maxA}.
     *
     * <p>Optional limits (ignored if not positive): {@code [minA, maxA]} clips the bounds on
     * {@code a} (default: the positive finite doubles); {@code [minS, maxS]} sets the range
     * of {@code s}, which must be within the range of the contours (default: the common
     * range of the contours).
     *
     * <p>Samples are uniform in the coordinates {@code x = bits(t(s))} and
     * {@code y = bits(t(a))} for the chosen transforms (see {@link Coordinate}). With the
     * values ({@code t(v) = v}) every representable {@code (s, a)} in the band has the same
     * probability. The transforms {@code s-1}, {@code a-1} (a >= 1) and {@code 1-a}
     * (a <= 1) increase the density close to 1: e.g. {@code bits(s-1)} gives each binade of
     * {@code s-1} the same weight. The value is recovered by the inverse transform with
     * rounding, so several coordinates can map to the same double; the density over the
     * doubles is then weighted. The range of a is limited to {@code a >= 1 + 2^-52} for
     * {@code a-1} and to {@code 2^-53 <= a <= 1 - 2^-53} for {@code 1-a}: the value
     * {@code a = 1} is excluded as every {@code t} below the spacing of the doubles at 1
     * would round to it.
     *
     * <p>The range of {@code x} is split at the ends of the contour pieces, so in each piece
     * each bound is a single quadratic of {@code bits(s)} (or a constant). A piece is chosen
     * with probability proportional to {@code dx * Wmax}, where {@code Wmax} is a bound on
     * the number of coordinates {@code y} in the band for any {@code x} in the piece;
     * {@code x} is uniform in the piece and accepted with probability {@code W(x) / Wmax};
     * {@code y} is then uniform in the band at {@code x}. This is exact for the contour
     * model. The bound is checked for every trial.
     *
     * <p>The contour model is within a tolerance of the true contour (see
     * {@link ContourBuilder}). Samples close to a contour may be just outside the band.
     * These are valid test data: the reference value is computed independently.
     *
     * @param lowerFile Contour file for the lower bound on a (may be empty).
     * @param bl Lower bound contour target 2^bl.
     * @param upperFile Contour file for the upper bound on a (may be empty).
     * @param bu Upper bound contour target 2^bu.
     * @param eps Relative tolerance for the contour values.
     * @param samples Number of samples.
     * @param minS Minimum s (ignored if not positive).
     * @param maxS Maximum s (ignored if not positive).
     * @param minA Minimum a (ignored if not positive).
     * @param maxA Maximum a (ignored if not positive).
     * @param sc Coordinate for s (VALUE or MINUS_ONE).
     * @param ac Coordinate for a.
     */
    @ParameterizedTest
    @CsvSource({
        // a in [1, 2^53] under the 2^-1075 contour (non-zero result).
        // Densities: (s, a), (s-1, a), (s, a-1), (s-1, a-1).
        "'', 0, hzeta_rs_2p-1075.csv, -1075, 1e-6, 75000, 0, 0, 1, 9007199254740992, VALUE, VALUE",
        "'', 0, hzeta_rs_2p-1075.csv, -1075, 1e-6, 75000, 0, 0, 1, 9007199254740992, MINUS_ONE, VALUE",
        "'', 0, hzeta_rs_2p-1075.csv, -1075, 1e-6, 75000, 0, 0, 1, 9007199254740992, VALUE, MINUS_ONE",
        "'', 0, hzeta_rs_2p-1075.csv, -1075, 1e-6, 75000, 0, 0, 1, 9007199254740992, MINUS_ONE, MINUS_ONE",
        // a > 2^53 under the 2^-1075 contour (s < ~21). Densities: (s, a), (s-1, a).
        "'', 0, hzeta_rs_2p-1075.csv, -1075, 1e-6, 2500, 0, 0, 9007199254740992, 0, VALUE, VALUE",
        "'', 0, hzeta_rs_2p-1075.csv, -1075, 1e-6, 2500, 0, 0, 9007199254740992, 0, MINUS_ONE, VALUE",
        // a < 1 between the 2^108 and 2^-1075 contours (a <= 1 - 2^-53).
        // Densities: (s, a), (s-1, a), (s, 1-a), (s-1, 1-a).
        "hzeta_rs_2p108.csv, 108, hzeta_rs_2p-1075.csv, -1075, 1e-6, 75000, 0, 0, 0, 0.9999999999999999, VALUE, VALUE",
        "hzeta_rs_2p108.csv, 108, hzeta_rs_2p-1075.csv, -1075, 1e-6, 75000, 0, 0, 0, 0.9999999999999999, MINUS_ONE, VALUE",
        "hzeta_rs_2p108.csv, 108, hzeta_rs_2p-1075.csv, -1075, 1e-6, 75000, 0, 0, 0, 0.9999999999999999, VALUE, ONE_MINUS",
        "hzeta_rs_2p108.csv, 108, hzeta_rs_2p-1075.csv, -1075, 1e-6, 75000, 0, 0, 0, 0.9999999999999999, MINUS_ONE, ONE_MINUS",
        // Pole: s-1 in [2^-52, 2^-44], a in [0.5, 1 - 2^-53]
        "hzeta_rs_2p108.csv, 108, hzeta_rs_2p-1075.csv, -1075, 1e-6, 5000, 0, 1.0000000000000568, 0.5, 0.9999999999999999, MINUS_ONE, ONE_MINUS",
    })
    @Disabled("Used to generate test data")
    void testDataWithinDomainReal(String lowerFile, int bl, String upperFile, int bu,
        double eps, int samples, double minS, double maxS, double minA, double maxA,
        Coordinate sc, Coordinate ac) throws IOException {
        Assertions.assertNotEquals(Coordinate.ONE_MINUS, sc, "s > 1");
        final PiecewiseContour lower = lowerFile == null || lowerFile.isEmpty() ?
            null : PiecewiseContour.load(lowerFile, bl, eps);
        final PiecewiseContour upper = upperFile == null || upperFile.isEmpty() ?
            null : PiecewiseContour.load(upperFile, bu, eps);
        if (lower != null && upper != null) {
            Assertions.assertTrue(bl > bu, "Lower bound contour must be above the upper bound contour");
        }

        // Range of s: the common range of the contours, limited by [minS, maxS]
        double s0 = minS > 0 ? minS : 1;
        double s1 = maxS > 0 ? maxS : Double.POSITIVE_INFINITY;
        for (final PiecewiseContour c : new PiecewiseContour[] {lower, upper}) {
            if (c != null) {
                Assertions.assertTrue(minS <= 0 || minS >= c.minS(), () -> "minS outside the contour");
                Assertions.assertTrue(maxS <= 0 || maxS <= c.maxS(), () -> "maxS outside the contour");
                s0 = Math.max(s0, c.minS());
                s1 = Math.min(s1, c.maxS());
            }
        }
        Assertions.assertTrue(s0 > 1 && s0 < s1 && s1 < Double.POSITIVE_INFINITY, "Invalid range of s");
        // Coordinates x = bits(t(s))
        final long x0 = sc.toX(s0);
        final long x1 = sc.toX(s1);

        // Limits on the contour coordinate bits(a) - bits(1)
        long cl = minA > 0 ? PiecewiseContour.toY(minA) : PiecewiseContour.Y_MIN;
        long ch = maxA > 0 ? PiecewiseContour.toY(maxA) : PiecewiseContour.Y_MAX;
        // The transform of a must be positive and exclude a = 1: every t below the
        // spacing of the doubles at 1 would round to a = 1 (a spike at the pole of t).
        if (ac == Coordinate.MINUS_ONE) {
            cl = Math.max(cl, PiecewiseContour.toY(Math.nextUp(1.0)));
        } else if (ac == Coordinate.ONE_MINUS) {
            ch = Math.min(ch, PiecewiseContour.toY(Math.nextDown(1.0)));
        }
        Assertions.assertTrue(cl <= ch, "Invalid range of a");

        // Pieces: split at the ends of the contour pieces
        final TreeSet<Long> breaks = new TreeSet<>();
        breaks.add(x0);
        breaks.add(x1);
        for (final PiecewiseContour c : new PiecewiseContour[] {lower, upper}) {
            if (c != null) {
                for (int i = 0; i < c.size(); i += 2) {
                    final long x = sc.toX(Double.longBitsToDouble(c.nodeX(i)));
                    if (x0 < x && x < x1) {
                        breaks.add(x);
                    }
                }
            }
        }
        final long[] bx = breaks.stream().mapToLong(Long::longValue).toArray();
        final int np = bx.length - 1;
        // Piece i is x in [xa[i], xe[i]] (the shared end is in the piece to the right)
        final long[] xa = Arrays.copyOf(bx, np);
        final long[] xe = new long[np];
        // Bound on the number of doubles a for any x in the piece
        final double[] wmax = new double[np];
        final double[] weight = new double[np];
        int empty = 0;
        for (int i = 0; i < np; i++) {
            xe[i] = i == np - 1 ? bx[i + 1] : bx[i + 1] - 1;
            // Interval of bits(s)
            final long xsa = Double.doubleToRawLongBits(sc.toV(xa[i]));
            final long xse = Double.doubleToRawLongBits(sc.toV(xe[i]));
            wmax[i] = widthBound(lower, upper, cl, ch, xsa, xse, ac);
            weight[i] = (xe[i] - xa[i] + 1.0) * wmax[i];
            if (wmax[i] == 0) {
                empty++;
            }
        }
        final double bound = Arrays.stream(weight).sum();
        Assertions.assertTrue(bound > 0, "No domain to sample");

        // For consistency we keep the same random source as other tests.
        final SplittableRandom rng = new SplittableRandom(SEED);
        final SharedStateDiscreteSampler sampler =
            AliasMethodDiscreteSampler.of(rng::nextLong, Arrays.stream(weight).map(w -> w / bound).toArray());
        final ArrayList<double[]> data = new ArrayList<>(samples);
        long trials = 0;
        while (data.size() < samples) {
            trials++;
            final int i = sampler.sample();
            final double s = sc.toV(rng.nextLong(xa[i], xe[i] + 1));
            final long x = Double.doubleToRawLongBits(s);
            final long lo = lower == null ? cl : Math.max(cl, (long) Math.ceil(lower.y(x)));
            final long hi = upper == null ? ch : Math.min(ch, (long) Math.floor(upper.y(x)));
            if (hi < lo) {
                continue;
            }
            // Range of the coordinate y
            final long[] r = ac == Coordinate.VALUE ?
                new long[] {lo, hi} :
                ac.range(PiecewiseContour.toA(lo), PiecewiseContour.toA(hi));
            final long n = r[1] - r[0] + 1;
            if (n <= 0) {
                continue;
            }
            Assertions.assertTrue(n <= wmax[i],
                () -> String.format("Width above the bound: s=%s, n=%d, bound=%s", s, n, wmax[i]));
            if (rng.nextDouble() * wmax[i] < n) {
                final long y = r[0] + rng.nextLong(n);
                data.add(new double[] {s, ac == Coordinate.VALUE ? PiecewiseContour.toA(y) : ac.toV(y)});
            }
        }
        final double acceptance = (double) samples / trials;

        // Sort by a then s
        final Comparator<double[]> cs = Comparator.comparingDouble(x -> x[0]);
        final Comparator<double[]> ca = Comparator.comparingDouble(x -> x[1]);
        data.sort(ca.thenComparing(cs));

        // Name the file using the range filters and the bounding contours
        final StringBuilder name = new StringBuilder(64).append("hzeta_rs_domain")
            .append(sc.token("s")).append(ac.token("a"));
        if (minS > 0 || maxS > 0) {
            name.append("_s").append(nameFormat(s0)).append('_').append(nameFormat(s1));
        }
        if (minA > 0 || maxA > 0) {
            name.append("_a").append(minA > 0 ? nameFormat(minA) : "0")
                .append('_').append(maxA > 0 ? nameFormat(maxA) : "max");
        }
        if (lower != null) {
            name.append("_2p").append(bl);
        }
        if (upper != null) {
            name.append("_2p").append(bu);
        }
        name.append(".txt");
        try (PrintStream out = getPrintStream(name.toString())) {
            out.printf("# Real s in [%s, %s]%n", s0, s1);
            if (lower != null) {
                out.printf("# Lower bound for a: %s (2^%d); max relative deviation = %.5g; clipped nodes = %d%n",
                    lowerFile, bl, lower.maxDeviation(), lower.clipped());
            }
            if (upper != null) {
                out.printf("# Upper bound for a: %s (2^%d); max relative deviation = %.5g; clipped nodes = %d%n",
                    upperFile, bu, upper.maxDeviation(), upper.clipped());
            }
            if (minA > 0) {
                out.printf("# Filtered: a >= %s%n", minA);
            }
            if (maxA > 0) {
                out.printf("# Filtered: a <= %s%n", maxA);
            }
            out.printf("# Density: uniform in (bits(%s), bits(%s))%n", sc.label("s"), ac.label("a"));
            out.printf("# Pieces: %d (empty %d)%n", np, empty);
            out.printf("# Bound on representable (s, a): %.6g; acceptance %.5f; estimated representable (s, a): %.6g%n",
                bound, acceptance, bound * acceptance);
            out.printf("# Samples: %d%n", samples);
            data.forEach(x -> out.printf("%s, %s%n", x[0], x[1]));
        }
    }

    /**
     * Compute a bound on the number of doubles {@code a} in the band between the lower and
     * upper bounds for any {@code x} in {@code [xa, xe]}. Each bound is a single quadratic
     * of a contour in the interval, or a constant if the contour is null; the bounds are
     * clipped to {@code [cl, ch]}.
     *
     * <p>The bound is the minimum of:
     * <ul>
     * <li>the maximum of the difference of the quadratics (exact if not clipped);
     * <li>the maximum of the clipped upper bound minus the minimum of the clipped lower
     * bound (tight if a limit clips the band).
     * </ul>
     * <p>The extremes are evaluated with the contour model at the interval ends and the
     * integers next to the vertex. A margin allows for rounding.
     *
     * <p>For a coordinate of a other than the value, the count is of the coordinates
     * {@code bits(t(a))} for a in the band. The transform is monotonic, so the bound is the
     * range of the coordinate for a between the minimum clipped lower bound and the maximum
     * clipped upper bound. The difference of the quadratics does not apply.
     *
     * @param lower Lower bound contour (or null).
     * @param upper Upper bound contour (or null).
     * @param cl Lower limit on y.
     * @param ch Upper limit on y.
     * @param xa Start of the interval (bits of s).
     * @param xe End of the interval (inclusive).
     * @param ac Coordinate for a.
     * @return the bound (zero if the band is empty)
     */
    private static double widthBound(PiecewiseContour lower, PiecewiseContour upper,
            long cl, long ch, long xa, long xe, Coordinate ac) {
        // Coefficients {A, S} about xa (a constant has none)
        final double[] kl = lower == null ? new double[2] : lower.coefficients(lower.piece(xa), xa);
        final double[] kh = upper == null ? new double[2] : upper.coefficients(upper.piece(xa), xa);
        final LongToDoubleFunction fl = lower == null ? x -> cl : lower::y;
        final LongToDoubleFunction fh = upper == null ? x -> ch : upper::y;
        final double[] el = extremes(fl, xa, xe, kl[0], kl[1]);
        final double[] eh = extremes(fh, xa, xe, kh[0], kh[1]);
        final double[] ed = extremes(x -> fh.applyAsDouble(x) - fl.applyAsDouble(x), xa, xe,
            kh[0] - kl[0], kh[1] - kl[1]);
        final double hi = Math.min(ch, eh[1]);
        final double lo = Math.max(cl, el[0]);
        if (ac != Coordinate.VALUE) {
            if (hi < lo) {
                return 0;
            }
            // Widen to integers. The margin of 1 each side allows for rounding of the model.
            final long yl = Math.max(cl, (long) Math.floor(lo) - 1);
            final long yh = Math.min(ch, (long) Math.ceil(hi) + 1);
            final long[] r = ac.range(PiecewiseContour.toA(yl), PiecewiseContour.toA(yh));
            return Math.max(0, r[1] - r[0] + 1);
        }
        final double w = Math.min(hi - lo, ed[1]);
        if (w < 0) {
            // The width is below 1 for every x (floor(hi) < ceil(lo) for w < 0)
            return 0;
        }
        // Count of integers in [ceil(lo), floor(hi)] <= w + 1.
        // Margin for rounding of the model (relative ~2^-50 of y) and the vertex location.
        return w + 2 + 0x1.0p-40 * (Math.abs(hi) + Math.abs(lo));
    }

    /**
     * Get the minimum and maximum of a quadratic function evaluated at the integers in
     * {@code [xa, xe]}. The candidates are the ends and the integers either side of the
     * vertex {@code xa + t}, {@code t = -S / (2A)}.
     *
     * @param f Function.
     * @param xa Start of the interval.
     * @param xe End of the interval (inclusive).
     * @param a2 Coefficient A about xa.
     * @param s1 Coefficient S about xa.
     * @return {min, max}
     */
    private static double[] extremes(LongToDoubleFunction f, long xa, long xe, double a2, double s1) {
        final double fa = f.applyAsDouble(xa);
        final double fe = f.applyAsDouble(xe);
        double min = Math.min(fa, fe);
        double max = Math.max(fa, fe);
        if (a2 != 0) {
            final double t = -s1 / (2 * a2);
            if (t > 0 && t < xe - xa) {
                final long xv = xa + (long) t;
                for (long x = xv; x <= Math.min(xv + 1, xe); x++) {
                    final double v = f.applyAsDouble(x);
                    min = Math.min(min, v);
                    max = Math.max(max, v);
                }
            }
        }
        return new double[] {min, max};
    }

    /**
     * Create test data for {@code s in [ls, us)} where the terms of the series are
     * sub-normal.
     *
     * <p>Note: The 1023 and 1040 files when evaluated with mpmath have disagreements
     * with the Java implementation. These were evaluated in MATLAB. 2 cases created
     * out-of-memory errors in MATLAB and were verified using WolframAlpha online.
     * See the test resource CSV file for details.
     */
    @ParameterizedTest
    @CsvSource({
        // (x+n)^-s ~ 2^-b
        // Asymptotic approximation @ 2^53.
        // Use min s ~ b / 53 ~ 19.28
        // Only some sub-normal terms
        "20, 1024, true, 9, 1023",
        // Many terms of the summation are sub-normal
        "20, 1024, true, 1, 1040",
        "20, 1024, true, 1, 1053",
        // Result should be sub-normal
        "20, 1024, true, 0.1, 1073",
    })
    @Disabled("Used to generate test data")
    void testDataSubNormalSample(double ls, double us, boolean uniforms, double n, int b) throws IOException {
        final SplittableRandom rng = new SplittableRandom(SEED);
        // Validate arguments
        Assertions.assertTrue(ls > 1);
        Assertions.assertTrue(us > ls);
        // Create samplers
        final DoubleSupplier s = createSampler(rng, ls, us, uniforms);

        final int size = 3000;
        final double factor = Math.log(2) * b;
        // Limit a to the range where a^-s will not be significantly larger than (a+n)^-s
        final double minA = 1.5;
        try (PrintStream out = getPrintStream(
            String.format("hzeta_s%s_%s_ap%s_subnormal%d.txt",
                shortFormat(ls), shortFormat(us), shortFormat(n), b))) {
            // Allow for rejection
            for (int i = 0, j = 0; i < 10 * size && j < size; i++) {
                final double ss = s.getAsDouble();
                // min normal = 2^1022. Use 1023 to ensure sub-normal (a+n).
                // (x+n)^-s ~ 2^-1023
                // x+n = exp(log(2) * 1023 / s)
                final double apn = Math.exp(factor / ss);
                // Require some range for selection of a
                if (apn - 1 < minA) {
                    // Reject ss as too large
                    continue;
                }
                j++;
                // If (a+n) is small, sample [a, a+n); otherwise use directly
                final double a = apn - n < apn ? rng.nextDouble(Math.max(minA, apn - n), apn) : apn;
                out.printf("%s, %s%n", ss, a);
            }
        }
    }

    /**
     * Create test data for {@code s in [ls, ls + 2, ..., us - 2, us]}
     * and {@code a in -( [la, ua] + offset +/- 2^-b )}.
     *
     * <p>The parameters for {@code s} create either an even or odd series.
     *
     * <p>The parameter {@code a} is a uniform integer sample in a range. This has an
     * offset applied and a uniform wobble. This allows sampling around the poles
     * at integer values, or the location of greatest cancellation when {@code s}
     * is odd at half-integer values.
     *
     * <p>Note: Evaluation of large negative a is not possible using the resource
     * script {@code hzeta.py}. Use of mpmath returns complex results when abs(a) >> dps
     * (dps is the mpmath digits of decimal precision). Using dps=70 is sufficient.
     */
    @ParameterizedTest
    @CsvSource({
        // a = -[1.5, 15.5] +/- 0.5
        "2, 4, 1, 15, 0.5, 1",
        "3, 5, 1, 15, 0.5, 1",
        // a = -[40.5, 99.5] +/- 0.5
        "2, 4, 40, 99, 0.5, 1",
        "3, 5, 40, 99, 0.5, 1",
        // a = -[1, 15] +/- 9.31e-10
        // This approaches the pole at a = -1, -2, -3, ... and is easy to compute as
        // a single term dominates the result
        "2, 4, 1, 15, 0.0, 30",
        "3, 5, 1, 15, 0.0, 30",
        // a = -[1.5, 15.5] +/- 9.31e-10
        // This creates large cancellation when a ~ half-integer and requires
        // an extended precision power function to maintain precision over all
        // terms that cancel.
        "2, 4, 1, 15, 0.5, 30",
        "3, 5, 1, 15, 0.5, 30",
        // a = -[40.5, 99.5] +/- 9.31e-10
        "3, 5, 40, 99, 0.5, 30",
        // larger s and a. Avoid the poles at integer a.
        "6, 50, 400, 999, 0.5, 3",
        "7, 51, 400, 999, 0.5, 3",
    })
    @Disabled("Used to generate test data")
    void testDataNegativeASample(int ls, int us,
                                 int la, int ua, double offset, int b) throws IOException {
        final SplittableRandom rng = new SplittableRandom(SEED);
        // Validate arguments
        Assertions.assertTrue(ls >= 2);
        Assertions.assertTrue(us >= ls);
        Assertions.assertTrue((ls & 1) == (us & 1), "Must be odd or even series");
        Assertions.assertTrue(la >= 0);
        Assertions.assertTrue(ua > la);
        Assertions.assertTrue(b > 0);
        final double scale = Math.scalb(1, -b);
        // Check randomness can be added to the smallest a value
        Assertions.assertTrue(la + offset + 2 * scale != la + offset);
        // Create samplers
        // s in [ls, us]
        final int n = 1 + (us - ls) / 2;
        final IntSupplier s = () -> ls + 2 * rng.nextInt(n);
        // Create a signed random value in [-1, 1) and scale down.
        // signed 53-bits * 2^-53 * scale
        final double f = 0x1.0p-53 * scale;
        final int ra = ua - la + 1;
        final DoubleSupplier a = () -> la + rng.nextInt(ra) + offset + f * (rng.nextLong() >> 10);

        final int size = 3000;
        final StringBuilder name = new StringBuilder("hzeta_s")
            .append(ls).append('_').append(us).append("_na")
            .append(la).append('_').append(ua);
        if (offset != 0) {
            name.append("_p").append(shortFormat(offset));
        }
        name.append("_p0x1p").append(-b).append(".txt");
        try (PrintStream out = getPrintStream(name.toString())) {
            for (int i = 0; i < size; i++) {
                // skip the unlikely integer values of a
                final double x = a.getAsDouble();
                if (Math.rint(x) != x) {
                    out.printf("%d, %s%n", s.getAsInt(), -x);
                }
            }
        }
    }

    /**
     * Creates the sampler. The sample can be log-uniform in the range or uniform.
     *
     * @param rng the source of randomness
     * @param a the lower bound (inclusive)
     * @param b the upper bound (exclusive)
     * @param uniform if true sample from a uniform distribution.
     * @return the double supplier
     */
    private static DoubleSupplier createSampler(SplittableRandom rng, double a, double b, boolean uniform) {
        if (uniform) {
            final double range = b - a;
            return () -> a + rng.nextDouble() * range;
        }
        // limiting log-uniform distribution
        final long bits = Double.doubleToLongBits(a);
        final long range = Double.doubleToLongBits(b) - bits;
        return () -> Double.longBitsToDouble(bits + rng.nextLong(range));
    }

    @Test
    void testCreateRange() {
        // Bits: first a, n-th b, steps differ by at most 1, then exhausted
        for (final double[] ab : new double[][] {{Math.nextUp(1.0), 0x1.0p53}, {0x1.0p-53, 0.5},
                                                 {1.0, Math.nextUp(Math.nextUp(1.0))}}) {
            for (final int n : new int[] {2, 3, 7, 1000}) {
                final long range = Double.doubleToRawLongBits(ab[1]) - Double.doubleToRawLongBits(ab[0]);
                if (n - 1 > range) {
                    continue;
                }
                final DoubleSupplier s = createRange(n, ab[0], ab[1], false);
                long previous = Double.doubleToRawLongBits(s.getAsDouble());
                Assertions.assertEquals(Double.doubleToRawLongBits(ab[0]), previous);
                final long q = range / (n - 1);
                for (int i = 1; i < n; i++) {
                    final long x = Double.doubleToRawLongBits(s.getAsDouble());
                    final long step = x - previous;
                    Assertions.assertTrue(step == q || step == q + 1, "step");
                    previous = x;
                }
                Assertions.assertEquals(Double.doubleToRawLongBits(ab[1]), previous);
                Assertions.assertThrows(AssertionError.class, s::getAsDouble);
            }
        }
        // Uniform: last value is b exactly
        final DoubleSupplier u = createRange(11, 0, 1, true);
        for (int i = 0; i < 10; i++) {
            Assertions.assertEquals(i * 0.1, u.getAsDouble(), 1e-15);
        }
        Assertions.assertEquals(1.0, u.getAsDouble());
        Assertions.assertThrows(AssertionError.class, u::getAsDouble);
        // n = 2 gives the end points
        for (final boolean uniform : new boolean[] {true, false}) {
            final DoubleSupplier s = createRange(2, 0.25, 0.75, uniform);
            Assertions.assertEquals(0.25, s.getAsDouble());
            Assertions.assertEquals(0.75, s.getAsDouble());
            // n = 1 requires a == b
            Assertions.assertEquals(0.5, createRange(1, 0.5, 0.5, uniform).getAsDouble());
            Assertions.assertThrows(AssertionError.class, () -> createRange(1, 0.5, 0.75, uniform));
            // Invalid
            Assertions.assertThrows(AssertionError.class, () -> createRange(0, 0.5, 0.75, uniform));
            Assertions.assertThrows(AssertionError.class, () -> createRange(-3, 0.5, 0.75, uniform));
            Assertions.assertThrows(AssertionError.class, () -> createRange(3, 0.75, 0.5, uniform));
        }
        // Bits require a >= 0 (and not -0.0)
        Assertions.assertThrows(AssertionError.class, () -> createRange(3, -1, 1, false));
        Assertions.assertThrows(AssertionError.class, () -> createRange(3, -0.0, 1, false));
    }

    /**
     * Enumerates the range [a, b] with {@code n} values. The first call to the returned
     * supplier returns {@code a} and the {@code n}-th call returns {@code b}. Further calls
     * raise an assertion error. The enumeration can be uniform in the value or uniform in
     * the bits of the value (log-uniform within each binade).
     *
     * <p>Uniform: value {@code i} is {@code a + i * (b - a) / (n - 1)}; the last value
     * is {@code b} exactly (the computed value may differ from b by rounding).
     *
     * <p>Bits: the range of the bits {@code R = bits(b) - bits(a)} is split into
     * {@code n - 1} steps of {@code q = R / (n - 1)} with remainder {@code r}. Value
     * {@code i} has the bits {@code bits(a) + i * q + floor(i * r / (n - 1))}: the
     * remainder is spread evenly over the steps (steps differ by at most 1) and value
     * {@code n - 1} is {@code b}. This requires {@code a} to be positive (or +0.0) so the
     * bits are ordered as the values.
     *
     * <p>{@code n = 1} requires {@code a == b}.
     *
     * @param n number of values to generate (at least 1)
     * @param a the lower bound (inclusive)
     * @param b the upper bound (inclusive)
     * @param uniform if true enumerate uniformly in the value; otherwise in the bits
     * @return the double supplier
     */
    private static DoubleSupplier createRange(int n, double a, double b, boolean uniform) {
        Assertions.assertTrue(n >= 1, () -> "Number of values must be at least 1: " + n);
        Assertions.assertTrue(a <= b, () -> "Invalid range: [" + a + ", " + b + "]");
        if (n == 1) {
            Assertions.assertEquals(a, b, "A single value requires a == b");
        }
        final int[] i = {-1};
        final int last = n - 1;
        if (uniform) {
            final double step = last == 0 ? 0 : (b - a) / last;
            return () -> {
                final int k = ++i[0];
                Assertions.assertTrue(k <= last, "Range exhausted");
                return k == last ? b : a + k * step;
            };
        }
        Assertions.assertTrue(Double.doubleToRawLongBits(a) >= 0 && Double.isFinite(b),
            () -> "Bits enumeration requires 0 <= a <= b < inf: [" + a + ", " + b + "]");
        final long bits = Double.doubleToRawLongBits(a);
        final long range = Double.doubleToRawLongBits(b) - bits;
        final long q = last == 0 ? 0 : range / last;
        final long r = last == 0 ? 0 : range % last;
        return () -> {
            final int k = ++i[0];
            Assertions.assertTrue(k <= last, "Range exhausted");
            // k * r < n^2 cannot overflow
            return Double.longBitsToDouble(bits + k * q + (last == 0 ? 0 : k * r / last));
        };
    }

    /**
     * Format the double for a file name. The value is identified exactly where possible:
     * integers up to 2^20; powers of 2 as {@code 2pk}; {@code 1 +/- 2^k} as {@code 1p2pk}
     * and {@code 1m2pk}; otherwise the shortest decimal representation of the double (no
     * rounding to an integer, unlike {@link #shortFormat(double)}).
     *
     * @param d the double (finite, positive)
     * @return the string
     */
    private static String nameFormat(double d) {
        if (d == Math.rint(d) && d <= 0x1.0p20) {
            return Long.toString((long) d);
        }
        if (isPowerOf2(d)) {
            return "2p" + Math.getExponent(d);
        }
        if (d > 1 && isPowerOf2(d - 1)) {
            return "1p2p" + Math.getExponent(d - 1);
        }
        if (d < 1 && isPowerOf2(1 - d)) {
            return "1m2p" + Math.getExponent(1 - d);
        }
        return Double.toString(d).replaceFirst("\\.0$", "").replaceFirst("\\.0E", "E");
    }

    /**
     * Test if the value is a normal power of 2.
     *
     * @param d the double
     * @return true if a power of 2
     */
    private static boolean isPowerOf2(double d) {
        return d >= Double.MIN_NORMAL && d == Math.scalb(1.0, Math.getExponent(d));
    }

    /**
     * Format the double to a short string. Assumes doubles can be close to integer and
     * returns an integer representation.
     *
     * @param d the double
     * @return the string
     */
    private static String shortFormat(double d) {
        // Close to integer
        if (Math.abs(Math.rint(d) - d) < Math.abs(d) * 1e-5) {
            d = Math.rint(d);
        }
        if ((long) d == d) {
            return Long.toString((long) d);
        }
        final String s = Double.toString(d);
        // Remove trailing zeros for shorter length on integer representations
        return s.replaceFirst("\\.0$", "").replaceFirst("\\.0E", "E");
    }

    /**
     * Gets the prints the stream.
     * Adds a header line to the output indicating how the data was created.
     *
     * @param filename the filename
     * @return the stream
     */
    private static PrintStream getPrintStream(String filename) throws IOException {
        return getPrintStream(filename, HurwitzZetaTest.class.getSimpleName());
    }

    /**
     * Gets the prints the stream.
     * Adds a header line to the output indicating how the data was created.
     *
     * @param filename the filename
     * @param source the source of the data
     * @return the stream
     */
    static PrintStream getPrintStream(String filename, String source) throws IOException {
        final PrintStream out = new PrintStream(Files.newOutputStream(Paths.get("target", filename)));
        Stream.of(
            "# Licensed to the Apache Software Foundation (ASF) under one or more",
            "# contributor license agreements.  See the NOTICE file distributed with",
            "# this work for additional information regarding copyright ownership.",
            "# The ASF licenses this file to You under the Apache License, Version 2.0",
            "# (the \"License\"); you may not use this file except in compliance with",
            "# the License.  You may obtain a copy of the License at",
            "#",
            "#     https://www.apache.org/licenses/LICENSE-2.0",
            "#",
            "# Unless required by applicable law or agreed to in writing, software",
            "# distributed under the License is distributed on an \"AS IS\" BASIS,",
            "# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.",
            "# See the License for the specific language governing permissions and",
            "# limitations under the License.",
            "",
            "# Generated by " + source)
                .forEach(out::println);
        return out;
    }
}
