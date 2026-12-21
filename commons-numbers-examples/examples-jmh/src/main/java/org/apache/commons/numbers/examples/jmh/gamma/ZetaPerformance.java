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

package org.apache.commons.numbers.examples.jmh.gamma;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.List;
import java.util.SplittableRandom;
import java.util.concurrent.TimeUnit;
import java.util.function.DoubleBinaryOperator;
import java.util.function.DoubleUnaryOperator;
import java.util.stream.DoubleStream;
import org.apache.commons.numbers.core.DD;
import org.apache.commons.numbers.gamma.HurwitzZeta;
import org.apache.commons.numbers.gamma.RiemannZeta;
import org.openjdk.jmh.annotations.Benchmark;
import org.openjdk.jmh.annotations.BenchmarkMode;
import org.openjdk.jmh.annotations.Fork;
import org.openjdk.jmh.annotations.Level;
import org.openjdk.jmh.annotations.Measurement;
import org.openjdk.jmh.annotations.Mode;
import org.openjdk.jmh.annotations.OutputTimeUnit;
import org.openjdk.jmh.annotations.Param;
import org.openjdk.jmh.annotations.Scope;
import org.openjdk.jmh.annotations.Setup;
import org.openjdk.jmh.annotations.State;
import org.openjdk.jmh.annotations.Warmup;
import org.openjdk.jmh.infra.Blackhole;

/**
 * Executes a benchmark to estimate the speed of zeta function operations.
 */
@BenchmarkMode(Mode.AverageTime)
@OutputTimeUnit(TimeUnit.NANOSECONDS)
@Warmup(iterations = 5, time = 1, timeUnit = TimeUnit.SECONDS)
@Measurement(iterations = 5, time = 1, timeUnit = TimeUnit.SECONDS)
@State(Scope.Benchmark)
@Fork(value = 1, jvmArgs = {"-server", "-Xms512M", "-Xmx512M"})
public class ZetaPerformance {
    /** Number of terms of the series summation S.
     * Should match the final HurwitzZeta version for benchmarking comparisons. */
    static final int N = 8;
    /** Convergence epsilon for the sum of the tail function. This prevents summation
     * of terms that do not affect the final result. Equal to 2^-53. */
    private static final double EPS = 0x1.0p-53;
    /** Asymptotic threshold for large {@code a}. Used when {@code a + N} is not accurate.
     * Equal to 2^53 - 10. Allows testing with N in [7, 10]. */
    private static final double LARGE_A = (1L << 53) - 10;
    /** Threshold used when {@code a < 1} where {@code a^-s} == zeta(s, a) with the smallest supported
     * {@code s = 1 + 2^-52}. Set using zeta(s, 1) * 2^54. No possible evaluation of
     * all remaining terms for any s could be added to {@code a^-s} when {@code a < 1}.
     *
     * <p>Approximately equal to 2^106 thus remaining terms (all less than 1) cannot be added in
     * double-double precision. */
    private static final double LARGE_T0 = 8.11296384146066920939820185959e+31;
    /** Downscale to use on the initial rising factorial tail term (always above 1).
     * Equal to Double.MIN_NORMAL: 2^-1022. */
    private static final double DOWNSCALE = 0x1.0p-1022;
    /** Upscale to use on the initial probability tail term (always below 1).
     * Multiplicative inverse of Double.MIN_NORMAL: 2^1022. */
    private static final double UPSCALE = 0x1.0p1022;

    /**
     * Precomputed factors for {@code k}-th element of the tail function {@code T}
     * in double-double (DD) precision.
     * Uses Bernoulli number {@code B_2k} divided by {@code 2k!}.
     * TODO: Check this. It may be N=6.
     * Provides 25 terms which requires N=7 or higher.
     */
    private static final double[] F = {
        0.08333333333333333, // (1 / 6) / 2!
        -0.001388888888888889, // (-1 / 30) / 4!
        3.306878306878307E-5, // (1 / 42) / 6!
        -8.267195767195768E-7, // (-1 / 30) / 8!
        2.08767569878681E-8, // (5 / 66) / 10!
        -5.284190138687493E-10, // (-691 / 2730) / 12!
        1.3382536530684679E-11, // (7 / 6) / 14!
        -3.3896802963225827E-13, // (-3617 / 510) / 16!
        8.586062056277845E-15, // (43867 / 798) / 18!
        -2.174868698558062E-16, // (-174611 / 330) / 20!
        5.5090028283602295E-18, // (854513 / 138) / 22!
        -1.3954464685812522E-19, // (-236364091 / 2730) / 24!
        3.534707039629467E-21, // (8553103 / 6) / 26!
        -8.953517427037546E-23, // (-23749461029 / 870) / 28!
        2.267952452337683E-24, // (8615841276005 / 14322) / 30!
        -5.744790668872202E-26, // (-7709321041217 / 510) / 32!
        1.455172475614865E-27, // (2577687858367 / 6) / 34!
        -3.6859949406653103E-29, // (-26315271553053477373 / 1919190) / 36!
        9.336734257095045E-31, // (2929993913841559 / 6) / 38!
        -2.36502241570063E-32, // (-261082718496449122051 / 13530) / 40!
        5.990671762482134E-34, // (1520097643918070802691 / 1806) / 42!
        -1.5174548844682903E-35, // (-27833269579301024235023 / 690) / 44!
        3.843758125454189E-37, // (596451111593912163277961 / 282) / 46!
        -9.736353072646691E-39, // (-5609403368997817686249127547 / 46410) / 48!
        2.466247044200681E-40, // (495057205241079648212477525 / 66) / 50!
    };

    /**
     * Create {@code n} double values in {@code [min, max)}. Optionally the values can be
     * integers in {@code [min, max]}, and/or returned as negative.
     *
     * @param rng the source of randomness
     * @param n the number
     * @param minMax the range as "min:max"
     * @param integers the flag to return integer values
     * @param negative the flag to return negative values
     * @return the doubles
     */
    private static double[] doubles(SplittableRandom rng, int n, String minMax,
        boolean integers, boolean negative) {
        final int index = minMax.indexOf(':');
        final double min = Double.parseDouble(minMax.substring(0, index));
        final double max = Double.parseDouble(minMax.substring(index + 1));
        DoubleStream s = integers ?
            rng.ints(n, (int) min, (int) max + 1).asDoubleStream() :
            rng.doubles(n, min, max);
        if (negative) {
            s = s.map(x -> -x);
        }
        return s.toArray();
    }

    /**
     * Contains arrays of numbers for zeta(s, a) sampled uniformly from the ranges.
     *
     * <p>Samples are drawn using a fixed seed once per trial.
     */
    @State(Scope.Benchmark)
    public static class HurwitzZetaData {
        /** The size of the data. */
        @Param({"1000"})
        private int size;
        /** The range for s. */
        @Param({"1:4"})
        private String rangeS;
        /** The range for a. */
        @Param({
            // When a in [0, 1] the term a^-s dominates and any further terms
            // do not significantly impact the result
            "0:1",
            // When a in [1,16] the term (a+N) is inexact and an extended
            // precision power function can be used
            "1:16",
            // Avoid the asymptotic approximation at ~2^53 = 9007199254740992
            // This uses 1e12 which is 3/4 of the limit
            "16:1000000000000",
        })
        private String rangeA;
        /** The seed for the random samples. */
        @Param({"12345"})
        private long seed;

        /** The s values. */
        private double[] s;
        /** The a values. */
        private double[] a;

        /**
         * Gets the size of the array of numbers.
         *
         * @return the size
         */
        public int getSize() {
            return size;
        }

        /**
         * Gets the s values.
         *
         * @return the numbers
         */
        public double[] getS() {
            return s;
        }

        /**
         * Gets the a values.
         *
         * @return the numbers
         */
        public double[] getA() {
            return a;
        }

        /**
         * Create the numbers.
         */
        @Setup(Level.Trial)
        public void setup() {
            final SplittableRandom rng = new SplittableRandom(seed);
            s = doubles(rng, size, rangeS, false, false);
            a = doubles(rng, size, rangeA, false, false);
        }
    }

    /**
     * Contains arrays of numbers for zeta(s, a) sampled from the domain reference data
     * in the Commons Numbers gamma test resources.
     *
     * <p>The domain data covers the region of {@code (s, a)} where the result is
     * representable. It includes cases that are cheap to evaluate (e.g. a single term
     * {@code a^-s}, or a zero result) and cases that require the most terms. The rows
     * can be filtered to a bracket of {@code s} and {@code a} using the ranges
     * {@code [min, max)}, e.g. {@code -p rangeA=0:1,1:16,16:Infinity}. Samples are
     * drawn with replacement using a fixed seed once per trial. The bracket must contain
     * at least 100 rows, otherwise the setup fails with a message giving its coverage.
     *
     * <p>The source is either a named set ({@code domain} for {@code a >= 1};
     * {@code domainA01} for {@code a < 1}), or a colon-delimited list of resource
     * filenames, e.g. {@code -p source=hzeta_rs_domain_sm1_a0_1m2p-53_2p108_2p-1075.csv}.
     *
     * <p>Use {@code -p integerA=true} to sample the integer domain {@code a} in
     * {@code [1, 2^31)}, e.g. the use case of the zeta and Zipf distributions in
     * Commons Statistics. Each row with {@code a} in {@code [1, 2^31 - 1)} is mapped to
     * the two rows {@code floor(a)} and {@code ceil(a)}; the range for {@code a} is
     * applied to the integer values. Note that {@code a = 1} is computed using the
     * Riemann zeta function; it can be excluded using {@code -p rangeA=2:Infinity}.
     * The floor increases the result; the ceiling may move it below the domain
     * (to a zero result).
     */
    @State(Scope.Benchmark)
    public static class DomainHurwitzZetaData {
        /** Path of the test resources. */
        private static final String PATH = "/org/apache/commons/numbers/gamma/";
        /** Minimum number of rows in the bracket to sample from. */
        private static final int MIN_ROWS = 100;
        /** Message format for a bracket with too few rows. */
        private static final String INSUFFICIENT_DATA =
            "Insufficient data for %s: s=%s, a=%s: %d / %d rows (minimum %d)";
        /** Domain data for a >= 1: zeta(s, a) above 2^-1022 and 2^-1075.
         * Note: These are the first two DOMAIN_RESOURCES test resources of HurwitzZetaTest:
         * uniform in (bits(s), bits(a)). The others use other densities or target the region
         * a > 2^53 and would bias the sample. */
        private static final String[] DOMAIN = {
            "hzeta_domain_2p-1022.csv",
            "hzeta_domain_2p-1075.csv",
        };
        /** Domain data for a in (0, 1).
         * Note: This is the first of the DOMAIN_A01_RESOURCES test resources of
         * HurwitzZetaTest: uniform in (bits(s), bits(a)) between the zeta(s, a) contours
         * 2^108 and 2^-1075. The other resources use other densities or target special
         * regions (e.g. the single power region, or s near 1) and would bias the sample. */
        private static final String[] DOMAIN_A01 = {
            "hzeta_rs_domain_a0_1m2p-53_2p108_2p-1075.csv",
        };

        /** The size of the data. */
        @Param({"1000"})
        private int size;
        /** The source of the data: a named set, or a colon-delimited list of filenames. */
        @Param({"domain", "domainA01"})
        private String source;
        /** The range for s: [min, max). */
        @Param({"1:Infinity"})
        private String rangeS;
        /** The range for a: [min, max). */
        @Param({"0:Infinity"})
        private String rangeA;
        /** The seed for the sample. */
        @Param({"12345"})
        private long seed;
        /** Set to true to map a to the integers floor(a) and ceil(a). */
        @Param({"false"})
        private boolean integerA;

        /** The s values. */
        private double[] s;
        /** The a values. */
        private double[] a;

        /**
         * Gets the s values.
         *
         * @return the numbers
         */
        public double[] getS() {
            return s;
        }

        /**
         * Gets the a values.
         *
         * @return the numbers
         */
        public double[] getA() {
            return a;
        }

        /**
         * Create the numbers.
         */
        @Setup(Level.Trial)
        public void setup() {
            final String[] files;
            if ("domain".equals(source)) {
                files = DOMAIN;
            } else if ("domainA01".equals(source)) {
                files = DOMAIN_A01;
            } else {
                files = source.split(":");
            }
            final double[] rs = range(rangeS);
            final double[] ra = range(rangeA);
            final List<double[]> rows = new ArrayList<>();
            int total = 0;
            for (final String file : files) {
                for (final double[] row : load(file)) {
                    if (integerA) {
                        // Map to integer a in [1, 2^31)
                        final double x = row[1];
                        if (x < 1 || x >= Integer.MAX_VALUE) {
                            continue;
                        }
                        final double lo = Math.floor(x);
                        final double hi = Math.ceil(x);
                        total += add(rows, row[0], lo, rs, ra);
                        if (hi != lo) {
                            total += add(rows, row[0], hi, rs, ra);
                        }
                    } else {
                        total += add(rows, row[0], row[1], rs, ra);
                    }
                }
            }
            // Require enough distinct rows that the sample is not dominated by repeats
            if (rows.size() < MIN_ROWS) {
                throw new IllegalStateException(
                    String.format(INSUFFICIENT_DATA,
                        source, rangeS, rangeA, rows.size(), total, MIN_ROWS));
            }
            final SplittableRandom rng = new SplittableRandom(seed);
            s = new double[size];
            a = new double[size];
            for (int i = 0; i < size; i++) {
                final double[] row = rows.get(rng.nextInt(rows.size()));
                s[i] = row[0];
                a[i] = row[1];
            }
        }

        /**
         * Add the (s, a) pair to the rows if it is within the ranges {@code [min, max)}.
         *
         * @param rows the rows
         * @param s the s value
         * @param a the a value
         * @param rs the range for s
         * @param ra the range for a
         * @return 1 (the number of candidate rows)
         */
        private static int add(List<double[]> rows, double s, double a, double[] rs, double[] ra) {
            if (s >= rs[0] && s < rs[1] && a >= ra[0] && a < ra[1]) {
                rows.add(new double[] {s, a});
            }
            return 1;
        }

        /**
         * Parse the range "min:max".
         *
         * @param minMax the range as "min:max"
         * @return the range
         */
        private static double[] range(String minMax) {
            final int index = minMax.indexOf(':');
            return new double[] {
                Double.parseDouble(minMax.substring(0, index)),
                Double.parseDouble(minMax.substring(index + 1)),
            };
        }

        /**
         * Load the (s, a) values from the resource. Lines are "s, a, zeta(s, a)";
         * comment lines start with '#'.
         *
         * @param file the resource filename
         * @return the (s, a) rows
         */
        private static List<double[]> load(String file) {
            final List<double[]> rows = new ArrayList<>();
            try (InputStream in = ZetaPerformance.class.getResourceAsStream(PATH + file)) {
                if (in == null) {
                    throw new IllegalStateException("Missing resource: " + PATH + file);
                }
                try (BufferedReader br = new BufferedReader(new InputStreamReader(in, StandardCharsets.UTF_8))) {
                    for (String line = br.readLine(); line != null; line = br.readLine()) {
                        if (line.isEmpty() || line.charAt(0) == '#') {
                            continue;
                        }
                        final int i = line.indexOf(',');
                        final int j = line.indexOf(',', i + 1);
                        rows.add(new double[] {
                            Double.parseDouble(line.substring(0, i).trim()),
                            Double.parseDouble(line.substring(i + 1, j).trim()),
                        });
                    }
                }
            } catch (IOException ex) {
                throw new UncheckedIOException(ex);
            }
            return rows;
        }
    }

    /**
     * Contains arrays of numbers for zeta(s, a) with negative {@code a}.
     *
     * <p>Samples are drawn using a fixed seed once per trial.
     */
    @State(Scope.Benchmark)
    public static class NegativeHurwitzZetaData {
        /** The size of the data. */
        @Param({"1000"})
        private int size;
        /** The range for s (upper bound inclusive). */
        @Param({"2:5", "6:35"})
        private String rangeS;
        /** The range for a. */
        @Param({
            // When |a| is small the terms (a+k)^-s for negative (a+k) can be computed
            // as a series sum
            "0:10",
            // When |a| is large the series sum is expensive and can be computed
            // using a difference of zeta functions
            "100:10000",
        })
        private String rangeA;
        /** The seed for the random samples. */
        @Param({"12345"})
        private long seed;

        /** The s values. */
        private double[] s;
        /** The a values. */
        private double[] a;

        /**
         * Gets the size of the array of numbers.
         *
         * @return the size
         */
        public int getSize() {
            return size;
        }

        /**
         * Gets the s values.
         *
         * @return the numbers
         */
        public double[] getS() {
            return s;
        }

        /**
         * Gets the a values.
         *
         * @return the numbers
         */
        public double[] getA() {
            return a;
        }

        /**
         * Create the numbers.
         */
        @Setup(Level.Trial)
        public void setup() {
            final SplittableRandom rng = new SplittableRandom(seed);
            // Require integer s and negative a
            s = doubles(rng, size, rangeS, true, false);
            a = doubles(rng, size, rangeA, false, true);
        }
    }

    /**
     * Contains arrays of numbers for zeta(s, a) with negative {@code a} and integer {@code s}
     * sampled from the reference data in the Commons Numbers gamma test resources.
     *
     * <p>The source is either a named set or a colon-delimited list of resource filenames:
     *
     * <ul>
     * <li>{@code domainNA}: the finite domain {@code a < 0} with log-uniform {@code s} in
     * {@code [2, 1023]}; {@code |a|} in {@code (1, 2^52)} and {@code (0, 1)} (uniform in the
     * bits of {@code |a|} or {@code 1 - |a|}). Low cancellation for most rows.
     * <li>{@code cancellationNA}: odd {@code s} close to the roots of the function, with the
     * cancellation of the sum of the terms either side of zero spread up to the limit for
     * the double {@code a}. Most rows require extended precision.
     * </ul>
     *
     * <p>Rows are filtered to the ranges {@code [min, max)} of {@code s} and {@code a}
     * and drawn with replacement using a fixed seed once per trial.
     *
     * @see DomainHurwitzZetaData
     */
    @State(Scope.Benchmark)
    public static class NegativeDomainHurwitzZetaData {
        /** Domain data for a < 0 (DOMAIN_NA_RESOURCES of HurwitzZetaTest). */
        private static final String[] DOMAIN_NA = {
            "hzeta_negd_s2_1023_na1_2p52_finite_sum.csv",
            "hzeta_negd_s2_1023_na1_2p52_finite_matlab.csv",
            "hzeta_negd_s2_1023_na1_2p52_finite_refl.csv",
            "hzeta_negd_s2_1023_na0_1_multi.csv",
            "hzeta_negd_s2_1023_na0_1_1ma_multi.csv",
            "hzeta_negd_s2_1023_na0_1_single.csv",
            "hzeta_negd_s2_1023_na0_1_1ma_single.csv",
        };
        /** Cancellation data for odd s and a < 0 (DOMAIN_NA_CANCELLATION_ODD_RESOURCES of
         * HurwitzZetaTest). */
        private static final String[] CANCELLATION_NA = {
            "hzeta_negc_s3_21_na0.5_65536_root.csv",
            "hzeta_negc_s3_21_na0.5_65536_half.csv",
            "hzeta_negc_s23_1067_na0.5_65536_root.csv",
            "hzeta_negc_s23_1067_na0.5_65536_half.csv",
            "hzeta_negc_s3_21_na0.5_2p52_c_root_sum.csv",
            "hzeta_negc_s3_21_na0.5_2p52_c_half_sum.csv",
            "hzeta_negc_s3_21_na0.5_2p52_c_half_matlab.csv",
            "hzeta_negc_s23_1067_na0.5_2p52_logs_c_root_sum.csv",
            "hzeta_negc_s23_1067_na0.5_2p52_logs_c_half_sum.csv",
            "hzeta_negc_s23_1067_na0.5_2p52_logs_c_half_matlab.csv",
            "hzeta_negc_s23_1067_na0.5_2p52_logs_c_half_refl.csv",
        };

        /** The size of the data. */
        @Param({"1000"})
        private int size;
        /** The source of the data: a named set, or a colon-delimited list of filenames. */
        @Param({"domainNA", "cancellationNA"})
        private String source;
        /** The range for s: [min, max). */
        @Param({"2:Infinity"})
        private String rangeS;
        /** The range for a: [min, max). */
        @Param({"-Infinity:0"})
        private String rangeA;
        /** The seed for the sample. */
        @Param({"12345"})
        private long seed;

        /** The s values. */
        private double[] s;
        /** The a values. */
        private double[] a;

        /**
         * Gets the s values.
         *
         * @return the numbers
         */
        public double[] getS() {
            return s;
        }

        /**
         * Gets the a values.
         *
         * @return the numbers
         */
        public double[] getA() {
            return a;
        }

        /**
         * Create the numbers.
         */
        @Setup(Level.Trial)
        public void setup() {
            final String[] files;
            if ("domainNA".equals(source)) {
                files = DOMAIN_NA;
            } else if ("cancellationNA".equals(source)) {
                files = CANCELLATION_NA;
            } else {
                files = source.split(":");
            }
            final double[] rs = DomainHurwitzZetaData.range(rangeS);
            final double[] ra = DomainHurwitzZetaData.range(rangeA);
            final List<double[]> rows = new ArrayList<>();
            int total = 0;
            for (final String file : files) {
                for (final double[] row : DomainHurwitzZetaData.load(file)) {
                    total += DomainHurwitzZetaData.add(rows, row[0], row[1], rs, ra);
                }
            }
            if (rows.size() < DomainHurwitzZetaData.MIN_ROWS) {
                throw new IllegalStateException(
                    String.format(DomainHurwitzZetaData.INSUFFICIENT_DATA,
                        source, rangeS, rangeA, rows.size(), total, DomainHurwitzZetaData.MIN_ROWS));
            }
            final SplittableRandom rng = new SplittableRandom(seed);
            s = new double[size];
            a = new double[size];
            for (int i = 0; i < size; i++) {
                final double[] row = rows.get(rng.nextInt(rows.size()));
                s[i] = row[0];
                a[i] = row[1];
            }
        }
    }

    /**
     * Contains arrays of numbers for zeta(s) or zeta(s, 1).
     *
     * <p>Samples are drawn using a fixed seed once per trial.
     */
    @State(Scope.Benchmark)
    public static class RiemannZetaData {
        /** The size of the data. */
        @Param({"1000"})
        private int size;
        /**
         * The range for s.
         *
         * <p>The Boost implementation has rational approximations for
         * ranges: 0-1; 1-2; 2-4; 4-7*; 7-15*; 15-36*
         * (* use an Math.exp call).
         *
         * <p>Above s=36 the function is effectively 1.0 + 2^-s in double precision;
         * above s=53 the function is ~1.0.
         */
        @Param({
            "0:4",
            "4:36",
            "36:53",
            "0:53",
            })
        private String rangeS;
        /**
         * Set to true to use integer s in {@code [min, max]}. Integer s
         * uses a look-up table of the result.
         */
        @Param({"false"})
        private boolean integerS;
        /** The seed for the random samples. */
        @Param({"12345"})
        private long seed;

        /** The s values. */
        private double[] s;

        /**
         * Gets the size of the array of numbers.
         *
         * @return the size
         */
        public int getSize() {
            return size;
        }

        /**
         * Gets the s values.
         *
         * @return the numbers
         */
        public double[] getS() {
            return s;
        }

        /**
         * Create the numbers.
         */
        @Setup(Level.Trial)
        public void setup() {
            final SplittableRandom rng = new SplittableRandom(seed);
            s = doubles(rng, size, rangeS, integerS, false);
        }
    }

    /**
     * Contains arrays of numbers {@code (x, z)} for a power {@code x^z} close to 1, as used
     * for {@code x^(1-s)} at the Euler-Maclaurin exit {@code x = a + k} near the pole
     * {@code s = 1}.
     *
     * <p>{@code x} is uniform in {@code [min, max)}; {@code z} is negative with
     * {@code |z|} log-uniform: {@code 2^e * (1 + u)}, {@code e} uniform in the integer
     * range {@code [min, max]} of binary exponents and {@code u} uniform in {@code [0, 1)}.
     *
     * <p>Samples are drawn using a fixed seed once per trial.
     */
    @State(Scope.Benchmark)
    public static class SmallPowData {
        /** The size of the data. */
        @Param({"1000"})
        private int size;
        /** The range for x. */
        @Param({"2:16"})
        private String rangeX;
        /** The range for the binary exponent of |z|. */
        @Param({"-52:-1"})
        private String rangeExpZ;
        /** The seed for the random samples. */
        @Param({"12345"})
        private long seed;

        /** The x values. */
        private double[] x;
        /** The z values. */
        private double[] z;

        /**
         * Gets the x values.
         *
         * @return the numbers
         */
        public double[] getX() {
            return x;
        }

        /**
         * Gets the z values.
         *
         * @return the numbers
         */
        public double[] getZ() {
            return z;
        }

        /**
         * Create the numbers.
         */
        @Setup(Level.Trial)
        public void setup() {
            final SplittableRandom rng = new SplittableRandom(seed);
            x = doubles(rng, size, rangeX, false, false);
            final int index = rangeExpZ.indexOf(':');
            final int min = Integer.parseInt(rangeExpZ.substring(0, index));
            final int max = Integer.parseInt(rangeExpZ.substring(index + 1));
            z = new double[size];
            for (int i = 0; i < size; i++) {
                z[i] = -Math.scalb(1 + rng.nextDouble(), rng.nextInt(min, max + 1));
            }
        }
    }

    /**
     * Computes the value of \( \zeta(s, a) \) over the domain \( s \gt 1 \) and
     * \( a \ne 0, -1, -2, \ldots, -n \).
     *
     * <p>Negative \( a \) is supported when \( s \) is an integer due to the support
     * for powers of negative real numbers.
     *
     * <p>Special cases:
     * <ul>
     * <li>If the argument \( s \) is 1, then the result is positive infinity.</li>
     * <li>If the argument \( s \lt 1 \), then the result is nan.</li>
     * <li>If the argument \( s \) is positive infinity and \( a \lt 1 \) then the result is positive infinity.</li>
     * <li>If the argument \( s \) is positive infinity and \( a = 1 \) then the result is 1.</li>
     * <li>If the argument \( s \) is positive infinity and \( a \gt 1 \) then the result is 0.</li>
     * <li>If the argument \( a \le 0 \) and is an integer, then the result is positive infinity.</li>
     * <li>If the argument \( a \lt 0 \) and \( s \) is not an integer, then the result is nan.</li>
     * <li>If the argument \( a \) is negative infinity, then the result is nan.</li>
     * <li>If either argument is nan, then the result is nan.</li>
     * </ul>
     *
     * <p>This method matches the implementation in {@link HurwitzZeta} and is modified for
     * the positive and negative {@code a} cases:
     *
     * <ul>
     * <li>{@code a > 0}: remove the extended precision power function
     * <li>{@code a > 0}: remove summation in double-double precision
     * <li>{@code a > 0}: remove summation of sub-normal terms in the series S
     * <li>{@code a < 0}: a method using double-double evaluation for all
     * {@code a} ({@link NegativeHurwitzZetaDD})
     * </ul>
     *
     * <p>The function has a max ULP error of twice the HurwitzZeta function at approximately
     * 4 versus 2 when {@code a} is positive.
     *
     * @param s Argument.
     * @param a Argument.
     * @param n Argument {@code n >= 7} for the series summation.
     * @return \( \zeta(s, a) \)
     */
    static double zeta(double s, double a, int n) {
        if (Double.isNaN(s) || Double.isNaN(a) || s < 1 || a == Double.NEGATIVE_INFINITY) {
            return Double.NaN;
        }
        // s >= 1
        // a > -infinity
        // Check special cases
        if (s == Double.POSITIVE_INFINITY) {
            if (a == 1) {
                // Riemman zeta
                return 1;
            }
            return a < 1 ? Double.POSITIVE_INFINITY : 0;
        }
        if (s == 1) {
            return Double.POSITIVE_INFINITY;
        }
        if (a <= 0) {
            // Negative a uses double-double evaluation to handle cancellation on odd s
            return a == 0 && Double.doubleToRawLongBits(a) == 0 ?
                Double.POSITIVE_INFINITY : NegativeHurwitzZetaDD.value(s, a);
        }
        return zetaImp(s, a, n);
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)} for positive {@code a}.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     * The domain of {@code a} is expected to be positive.
     *
     * <p>This method matches the implementation in {@link HurwitzZeta} and is modified to:
     *
     * <ul>
     * <li>remove the extended precision power function
     * <li>remove summation in double-double precision
     * <li>remove summation of sub-normal terms in the series S:
     *     This function is not accurate when any term is sub-normal.
     * </ul>
     *
     * <p>The function has a max ULP error higher then the HurwitzZeta function at approximately
     * 6 versus 2 when {@code a} is positive and terms are not sub-normal.
     *
     * @param s Argument {@code s > 1}
     * @param a Argument {@code a > 0}
     * @param n Argument {@code n >= 7}
     * @return zeta(s, a)
     */
    private static double zetaImp(double s, double a, final int n) {
        // First term
        final double t0 = Math.pow(a, -s);

        // Can overflow if 0 <= a < 1
        if (t0 >= LARGE_T0) {
            return t0;
        }

        // Asymptotic behavior as a -> inf
        // https://dlmf.nist.gov/25.11#E43
        // When a is large the series cannot use a+k.
        // This reduces to N=0 (no series sum S): the I term and the first term of T.
        if (a > LARGE_A || t0 == 0) {
            return Math.pow(a, 1 - s) / (s - 1) + t0 * 0.5;
        }

        // Now any (a+n)^-s cannot overflow and the sum cannot overflow

        // Methods are used to increase precision
        // - Scaling for sub-normal tail terms (no cost)
        // - Adding series terms in magnitude order (no cost)

        double p = Math.pow(a + n, -s);

        // Initialise sum with the first tail term
        double sum = 0.5 * p;
        // S : k in [0, n-1]
        // Note k=0 already computed as t0
        for (int k = n - 1; k > 0; k--) {
            // Descending k sums in order of magnitude for increased precision
            sum += Math.pow(a + k, -s);
        }

        // I
        final double ti = Math.pow(a + n, 1 - s) / (s - 1);

        // The dominant term may be t0 when a in [0, 1], or ti when a is large and s is small.
        // Adding in double-double precision handles either magnitude order.
        if (t0 > ti) {
            sum += ti;
            sum += t0;
        } else {
            sum += t0;
            sum += ti;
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
        double f = s * DOWNSCALE;
        // 2k - 1
        double k2 = 1;

        // Use to divide by (a+n)^2
        final double apn = DD.ofSum(a, n).square().hi();

        // The tail requires the most accurate start-point for (a+n)^-(1+s).
        // The tail is expected to be a small contribution to the result.
        // This term is not required to high accuracy so compute as
        // (a+n)^-s / (a+n).
        // Sub-normal p reduces accuracy
        if (p > Double.MIN_NORMAL) {
            p = UPSCALE * p / (a + n);
        } else {
            // Compute in parts with scaling: x^y = x^(y/2) * x^(y/2).
            // This is unlikely to be hit in benchmarks as it requires
            // s > 19 when a = 2^53
            p = Math.pow(a + n, (-s - 1) * 0.5);
            p = p * UPSCALE * p;
        }

        // Sum of an alternating series as each F changes sign.
        // Sum until terms will not impact the result.
        // Note: an extended precision sum here has no effect on the final result.
        final double stop = sum * EPS;
        double tsum = 0;
        int i;
        for (i = 0; i < F.length; i++) {
            final double t = f * p * F[i];
            tsum += t;
            if (Math.abs(t) <= stop) {
                break;
            }
            // Update (a+n)^-(2k-1+s)
            p /= apn;
            // f = s * (s+1) * (s+2) * ... * (s+2k-2)
            f *= s + k2;
            k2 += 1.0;
            f *= s + k2;
            k2 += 1.0;
        }
        return sum + tsum;
    }

    /**
     * Apply the function to all the numbers.
     *
     * @param x Numbers.
     * @param y Numbers.
     * @param fun Function.
     * @param bh Data sink.
     */
    private static void apply(double[] x, double[] y, DoubleBinaryOperator fun, Blackhole bh) {
        for (int i = 0; i < x.length; i++) {
            bh.consume(fun.applyAsDouble(x[i], y[i]));
        }
    }

    /**
     * Apply the function to all the numbers.
     *
     * @param x Numbers.
     * @param fun Function.
     * @param bh Data sink.
     */
    private static void apply(double[] x, DoubleUnaryOperator fun, Blackhole bh) {
        for (int i = 0; i < x.length; i++) {
            bh.consume(fun.applyAsDouble(x[i]));
        }
    }

    /**
     * Add function. This can be used to measure the JMH overhead of calling a function
     * on an array of numbers.
     *
     * @param x Number.
     * @param y Number.
     * @return the number
     */
    private static double add(double x, double y) {
        return x + y;
    }

    /**
     * Identity function. This can be used to measure the JMH overhead of calling a function
     * on an array of numbers.
     *
     * @param z Number.
     * @return the number
     */
    private static double identity(double z) {
        return z;
    }

    // Benchmark methods.
    // Benchmarks use function references to perform different operations on the numbers.

    /**
     * Baseline the JMH overhead for all the benchmarks that evaluate a function of
     * an array of a pair of numbers. All other methods are expected to be slower than this.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void baseline2(HurwitzZetaData data, Blackhole bh) {
        apply(data.getS(), data.getA(), ZetaPerformance::add, bh);
    }

    /**
     * Benchmark the HurwitzZeta function.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void hurwitzZeta(HurwitzZetaData data, Blackhole bh) {
        apply(data.getS(), data.getA(), HurwitzZeta::value, bh);
    }

    /**
     * Benchmark a standard precision implementation of the Hurwitz zeta function.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void hurwitzZetaStd(HurwitzZetaData data, Blackhole bh) {
        apply(data.getS(), data.getA(), (s, a) -> ZetaPerformance.zeta(s, a, N), bh);
    }

    /**
     * Benchmark a standard precision implementation of the Hurwitz zeta function.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void hurwitzZetaStd7(HurwitzZetaData data, Blackhole bh) {
        // n=7 is lowest possible value before significant error due to tail divergence.
        // result precision may lost even at n=7 compared to higher n.
        apply(data.getS(), data.getA(), (s, a) -> ZetaPerformance.zeta(s, a, 7), bh);
    }

    /**
     * Baseline the JMH overhead for the domain data benchmarks.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void baselineDomain(DomainHurwitzZetaData data, Blackhole bh) {
        apply(data.getS(), data.getA(), ZetaPerformance::add, bh);
    }

    /**
     * Benchmark the HurwitzZeta function using samples from the domain data.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void hurwitzZetaDomain(DomainHurwitzZetaData data, Blackhole bh) {
        apply(data.getS(), data.getA(), HurwitzZeta::value, bh);
    }

    /**
     * Benchmark a standard precision implementation of the Hurwitz zeta function using
     * samples from the domain data.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void hurwitzZetaStdDomain(DomainHurwitzZetaData data, Blackhole bh) {
        apply(data.getS(), data.getA(), (s, a) -> ZetaPerformance.zeta(s, a, N), bh);
    }

    /**
     * Benchmark the HurwitzZeta function with negative a.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void negativeHurwitzZeta(NegativeHurwitzZetaData data, Blackhole bh) {
        apply(data.getS(), data.getA(), HurwitzZeta::value, bh);
    }

    /**
     * Benchmark an implementation of the Hurwitz zeta function with negative a
     * using double-double evaluation for all a ({@link NegativeHurwitzZetaDD}).
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void negativeHurwitzZetaDD(NegativeHurwitzZetaData data, Blackhole bh) {
        apply(data.getS(), data.getA(), NegativeHurwitzZetaDD::value, bh);
    }

    /**
     * Benchmark an implementation of the Hurwitz zeta function with negative a
     * using double-double evaluation for all a with the minimum series lengths
     * ({@link NegativeHurwitzZetaDD#valueTuned(double, double)}).
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void negativeHurwitzZetaDDTuned(NegativeHurwitzZetaData data, Blackhole bh) {
        apply(data.getS(), data.getA(), NegativeHurwitzZetaDD::valueTuned, bh);
    }

    /**
     * Baseline the JMH overhead for the negative domain data benchmarks.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void baselineNegativeDomain(NegativeDomainHurwitzZetaData data, Blackhole bh) {
        apply(data.getS(), data.getA(), ZetaPerformance::add, bh);
    }

    /**
     * Benchmark the HurwitzZeta function with negative a sampled from the domain data.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void negativeHurwitzZetaDomain(NegativeDomainHurwitzZetaData data, Blackhole bh) {
        apply(data.getS(), data.getA(), HurwitzZeta::value, bh);
    }

    /**
     * Benchmark an implementation of the Hurwitz zeta function with negative a
     * ({@link NegativeHurwitzZetaDD}) sampled from the domain data.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void negativeHurwitzZetaDDDomain(NegativeDomainHurwitzZetaData data, Blackhole bh) {
        apply(data.getS(), data.getA(), NegativeHurwitzZetaDD::value, bh);
    }

    /**
     * Benchmark an implementation of the Hurwitz zeta function with negative a
     * with the minimum series lengths
     * ({@link NegativeHurwitzZetaDD#valueTuned(double, double)}) sampled from the domain data.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void negativeHurwitzZetaDDTunedDomain(NegativeDomainHurwitzZetaData data, Blackhole bh) {
        apply(data.getS(), data.getA(), NegativeHurwitzZetaDD::valueTuned, bh);
    }

    /**
     * Baseline the JMH overhead for all the benchmarks that evaluate a function of
     * an array of numbers. All other methods are expected to be slower than this.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void baseline1(RiemannZetaData data, Blackhole bh) {
        apply(data.getS(), ZetaPerformance::identity, bh);
    }

    /**
     * Benchmark the RiemannZeta function.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void riemannZeta(RiemannZetaData data, Blackhole bh) {
        apply(data.getS(), RiemannZeta::value, bh);
    }

    /**
     * Benchmark a standard precision implementation of the Riemann zeta function.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void riemannZetaStd(RiemannZetaData data, Blackhole bh) {
        apply(data.getS(), s -> ZetaPerformance.zeta(s, 1, N), bh);
    }

    /**
     * Benchmark a Math.pow(2, -s) for the Riemann zeta function.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void pow(RiemannZetaData data, Blackhole bh) {
        apply(data.getS(), s -> Math.pow(2, -s), bh);
    }

    /**
     * Benchmark a Math.exp(log(2) * -s) for the Riemann zeta function.
     * This function is not ULP accurate but may be faster than Math.pow(2, -s).
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void powExp(RiemannZetaData data, Blackhole bh) {
        apply(data.getS(), s -> Math.exp(0.6931471805599453 * -s), bh);
    }

    /**
     * Baseline the JMH overhead for the benchmarks of a power close to 1.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void baselineSmallPow(SmallPowData data, Blackhole bh) {
        apply(data.getX(), data.getZ(), ZetaPerformance::add, bh);
    }

    /**
     * Benchmark Math.pow(x, z) for a power close to 1.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void powSmall(SmallPowData data, Blackhole bh) {
        apply(data.getX(), data.getZ(), Math::pow, bh);
    }

    /**
     * Benchmark Math.expm1(z * Math.log(x)) for a power close to 1: the low part of
     * {@code x^z = 1 + expm1(z ln x)}.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void logExpm1(SmallPowData data, Blackhole bh) {
        apply(data.getX(), data.getZ(), (x, z) -> Math.expm1(z * Math.log(x)), bh);
    }

    /**
     * Benchmark Math.log(x) * z: the log part of {@link #logExpm1(SmallPowData, Blackhole)}.
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void logSmall(SmallPowData data, Blackhole bh) {
        apply(data.getX(), data.getZ(), (x, z) -> z * Math.log(x), bh);
    }

    /**
     * Benchmark Math.expm1(z * x): the expm1 part of
     * {@link #logExpm1(SmallPowData, Blackhole)} (x in place of the log).
     *
     * @param data Test data.
     * @param bh Data sink.
     */
    @Benchmark
    public void expm1Small(SmallPowData data, Blackhole bh) {
        apply(data.getX(), data.getZ(), (x, z) -> Math.expm1(z * x), bh);
    }
}
