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
import java.math.BigDecimal;
import java.util.Arrays;
import java.util.function.DoubleUnaryOperator;
import java.util.stream.Stream;
import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.MethodOrderer;
import org.junit.jupiter.api.Order;
import org.junit.jupiter.api.TestMethodOrder;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.EnumSource;
import org.junit.jupiter.params.provider.MethodSource;
import org.junit.jupiter.params.provider.ValueSource;
import org.junit.jupiter.params.provider.EnumSource.Mode;

/**
 * Tests for {@link BoostDigamma} and {@link BoostTrigamma}.
 *
 * <p>Note: Resource data files used in these tests have been extracted
 * from the Boost test files for the digamma and trigamma functions.
 */
@TestMethodOrder(MethodOrderer.OrderAnnotation.class)
class BoostDiTrigammaTest {
    /**
     * Reporting flag. When {@code >= 0} the version 1.3 Di/Trigamma functions
     * are tested and the error is reported to stdout.
     */
    private static int reporting = -1;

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

    /**
     * Define the test cases for each resource file.
     * This encapsulates the function to test, the expected maximum and RMS error, and
     * the resource file containing the data.
     */
    private enum TestCase implements TestError {
        // Note: The original Di/Trigamma fixtures are not run by default.
        // They can be enabled for reporting.
        T_DIGAMMA_DATA(BoostDiTrigammaTest.Digamma13::value, "digamma_data.csv", 9, 0.65),
        T_DIGAMMA_INT_DATA(BoostDiTrigammaTest.Digamma13::value, "digamma_int_data.csv", 14, 1.9),
        T_DIGAMMA_HALF_INT_DATA(BoostDiTrigammaTest.Digamma13::value, "digamma_half_int_data.csv", 125, 12.5),
        T_DIGAMMA_ROOT_DATA(BoostDiTrigammaTest.Digamma13::value, "digamma_root_data.csv", 16000, 1600),
        T_DIGAMMA_SMALL_DATA(BoostDiTrigammaTest.Digamma13::value, "digamma_small_data.csv", 1.1e6, 200000),
        T_DIGAMMA_NEG_DATA(BoostDiTrigammaTest.Digamma13::value, "digamma_neg_data.csv", 54000, 4600),
        DIGAMMA_DATA(BoostDigamma::digamma, "digamma_data.csv", 1.1, 0.4),
        DIGAMMA_INT_DATA(BoostDigamma::digamma, "digamma_int_data.csv", 1.0, 0.4),
        DIGAMMA_HALF_INT_DATA(BoostDigamma::digamma, "digamma_half_int_data.csv", 1.0, 0.35),
        DIGAMMA_ROOT_DATA(BoostDigamma::digamma, "digamma_root_data.csv", 1.5, 0.6),
        DIGAMMA_SMALL_DATA(BoostDigamma::digamma, "digamma_small_data.csv", 0.9, 0.4),
        DIGAMMA_NEG_DATA(BoostDigamma::digamma, "digamma_neg_data.csv", 340, 30),
        T_TRIGAMMA_INT_DATA(BoostDiTrigammaTest.Trigamma13::value, "trigamma_int_data.csv", -22000, 4700),
        T_TRIGAMMA_HALF_INT_DATA(BoostDiTrigammaTest.Trigamma13::value, "trigamma_half_int_data.csv", 20000, 11000),
        T_TRIGAMMA_SMALL_DATA(BoostDiTrigammaTest.Trigamma13::value, "trigamma_small_data.csv", 450000, 46000),
        T_TRIGAMMA_MED_DATA(BoostDiTrigammaTest.Trigamma13::value, "trigamma_medium_data.csv", 6000, 3000),
        T_TRIGAMMA_NEG_DATA(BoostDiTrigammaTest.Trigamma13::value, "trigamma_neg_data.csv", 14000, 7000),
        T_TRIGAMMA_NEG_SMALL_DATA(BoostDiTrigammaTest.Trigamma13::value, "trigamma_neg_small_data.csv", 22, 2.5),
        T_TRIGAMMA_NEG_HALF_DATA(BoostDiTrigammaTest.Trigamma13::value, "trigamma_neg_half_int_data.csv", 37, 37),
        TRIGAMMA_INT_DATA(BoostTrigamma::trigamma, "trigamma_int_data.csv", 0.8, 0.15),
        TRIGAMMA_HALF_INT_DATA(BoostTrigamma::trigamma, "trigamma_half_int_data.csv", 0.6, 0.2),
        TRIGAMMA_SMALL_DATA(BoostTrigamma::trigamma, "trigamma_small_data.csv", 0, 0),
        TRIGAMMA_MED_DATA(BoostTrigamma::trigamma, "trigamma_medium_data.csv", 0.9, 0.25),
        TRIGAMMA_NEG_DATA(BoostTrigamma::trigamma, "trigamma_neg_data.csv", 0, 0),
        TRIGAMMA_NEG_SMALL_DATA(BoostTrigamma::trigamma, "trigamma_neg_small_data.csv", 0, 0),
        TRIGAMMA_NEG_HALF_DATA(BoostTrigamma::trigamma, "trigamma_neg_half_int_data.csv", 0.7, 0.2),
        Z_TRIGAMMA_INT_DATA(BoostDiTrigammaTest::zeta2, "trigamma_int_data.csv", 1.1, 0.35),
        Z_TRIGAMMA_HALF_INT_DATA(BoostDiTrigammaTest::zeta2, "trigamma_half_int_data.csv", 0.9, 0.3),
        Z_TRIGAMMA_SMALL_DATA(BoostDiTrigammaTest::zeta2, "trigamma_small_data.csv", 0, 0),
        Z_TRIGAMMA_MED_DATA(BoostDiTrigammaTest::zeta2, "trigamma_medium_data.csv", 0.9, 0.3),
        Z_TRIGAMMA_NEG_DATA(BoostDiTrigammaTest::zeta2, "trigamma_neg_data.csv", 0, 0),
        Z_TRIGAMMA_NEG_SMALL_DATA(BoostDiTrigammaTest::zeta2, "trigamma_neg_small_data.csv", 0, 0),
        Z_TRIGAMMA_NEG_HALF_DATA(BoostDiTrigammaTest::zeta2, "trigamma_neg_half_int_data.csv", 0, 0);

//        Example output with reporting = 0
//        T_DIGAMMA_DATA                        max      7.93865   RMS   0.601620   mean      0.0349363  n  500
//        T_DIGAMMA_INT_DATA                    max      12.9555   RMS    1.71244   mean       0.334989  n  100
//        T_DIGAMMA_HALF_INT_DATA               max      117.972   RMS    11.8459   mean        1.82825  n  101
//        T_DIGAMMA_ROOT_DATA                   max      14861.0   RMS    1498.85   mean       -100.196  n  200
//        T_DIGAMMA_SMALL_DATA                  max  1.02488e+06   RMS     185338   mean       -42571.8  n   33
//        T_DIGAMMA_NEG_DATA                    max      52911.0   RMS    4503.61   mean        575.677  n  200
//        DIGAMMA_DATA                          max     0.987831   RMS   0.316799   mean     0.00355768  n  500
//        DIGAMMA_INT_DATA                      max     0.916689   RMS   0.358642   mean     -0.0749518  n  100
//        DIGAMMA_HALF_INT_DATA                 max     0.927770   RMS   0.289511   mean     -0.0282425  n  101
//        DIGAMMA_ROOT_DATA                     max      1.44295   RMS   0.539360   mean      -0.314893  n  200
//        DIGAMMA_SMALL_DATA                    max     0.851235   RMS   0.303128   mean     -0.0242290  n   33
//        DIGAMMA_NEG_DATA                      max      80.9962   RMS    8.17010   mean       -1.41228  n  200
//        T_TRIGAMMA_INT_DATA                   max      20231.9   RMS    4540.32   mean       -1496.00  n  500
//        T_TRIGAMMA_HALF_INT_DATA              max      18843.4   RMS    9616.21   mean       -7081.83  n  101
//        T_TRIGAMMA_SMALL_DATA                 max       431205   RMS    44759.0   mean       -5807.85  n   99
//        T_TRIGAMMA_MED_DATA                   max      5059.44   RMS    2793.63   mean       -2203.45  n  200
//        T_TRIGAMMA_NEG_DATA                   max      13354.0   RMS    6035.51   mean        411.373  n   41
//        T_TRIGAMMA_NEG_SMALL_DATA             max      20.0821   RMS    2.07840   mean       0.239588  n   99
//        T_TRIGAMMA_NEG_HALF_DATA              max      36.8791   RMS    36.4224   mean        36.4213  n   20
//        TRIGAMMA_INT_DATA                     max     0.726121   RMS  0.0995506   mean     -0.0132998  n  500
//        TRIGAMMA_HALF_INT_DATA                max     0.556071   RMS   0.139922   mean    -0.00559042  n  101
//        TRIGAMMA_SMALL_DATA                   max      0.00000   RMS    0.00000   mean        0.00000  n   99
//        TRIGAMMA_MED_DATA                     max     0.873412   RMS   0.224245   mean      0.0390368  n  200
//        TRIGAMMA_NEG_DATA                     max      0.00000   RMS    0.00000   mean        0.00000  n   41
//        TRIGAMMA_NEG_SMALL_DATA               max      0.00000   RMS    0.00000   mean        0.00000  n   99
//        TRIGAMMA_NEG_HALF_DATA                max     0.649331   RMS   0.191609   mean      0.0604240  n   20
//        Z_TRIGAMMA_INT_DATA                   max      1.00897   RMS   0.328518   mean     -0.0115194  n  500
//        Z_TRIGAMMA_HALF_INT_DATA              max     0.834470   RMS   0.290779   mean    -0.00594699  n  101
//        Z_TRIGAMMA_SMALL_DATA                 max      0.00000   RMS    0.00000   mean        0.00000  n   99
//        Z_TRIGAMMA_MED_DATA                   max     0.846705   RMS   0.286922   mean      0.0274811  n  200
//        Z_TRIGAMMA_NEG_DATA                   max      0.00000   RMS    0.00000   mean        0.00000  n   41
//        Z_TRIGAMMA_NEG_SMALL_DATA             max      0.00000   RMS    0.00000   mean        0.00000  n   99
//        Z_TRIGAMMA_NEG_HALF_DATA              max      0.00000   RMS    0.00000   mean        0.00000  n   20

        /** The function. */
        private final DoubleUnaryOperator fun;

        /** The filename containing the test data. */
        private final String filename;

        /** The maximum allowed ulp. */
        private final double maxUlp;

        /** The maximum allowed RMS ulp. */
        private final double rmsUlp;

        /**
         * Instantiates a new test case.
         *
         * @param fun function to test
         * @param filename Filename of the test data
         * @param maxUlp maximum allowed ulp
         * @param rmsUlp maximum allowed RMS ulp
         */
        TestCase(DoubleUnaryOperator fun, String filename, double maxUlp, double rmsUlp) {
            this.fun = fun;
            this.filename = filename;
            this.maxUlp = maxUlp;
            this.rmsUlp = rmsUlp;
        }

        /**
         * @return function to test
         */
        DoubleUnaryOperator getFunction() {
            return fun;
        }

        /**
         * @return Filename of the test data
         */
        String getFilename() {
            return filename;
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
     * Copy of Commons Numbers Digamma from version 1.3.
     * This includes fixes applied before the 1.4 release to the validated domain (NUMBERS-219).
     */
    private static final class Digamma13 {
        /** <a href="https://en.wikipedia.org/wiki/Euler-Mascheroni_constant">Euler-Mascheroni constant</a>. */
        private static final double GAMMA = 0.577215664901532860606512090082;

        /** C limit. */
        private static final double C_LIMIT = 49;
        /** S limit. */
        private static final double S_LIMIT = 1e-5;
        /** Fraction. */
        private static final double F_M1_12 = -1d / 12;
        /** Fraction. */
        private static final double F_1_120 = 1d / 120;
        /** Fraction. */
        private static final double F_M1_252 = -1d / 252;

        /** Private constructor. */
        private Digamma13() {
            // intentionally empty.
        }

        /**
         * Computes the digamma function.
         *
         * <p>This is an independently written implementation of the algorithm described in
         * <a href="https://www.uv.es/~bernardo/1976AppStatist.pdf">Jose Bernardo,
         * Algorithm AS 103: Psi (Digamma) Function, Applied Statistics, 1976</a>.
         * A <a href="https://en.wikipedia.org/wiki/Digamma_function#Reflection_formula">
         * reflection formula</a> is incorporated to improve performance on negative values.
         *
         * <p>Some of the constants have been changed to increase accuracy at the moderate
         * expense of run-time.  The result should be accurate to within {@code 1e-8}.
         * relative tolerance for {@code 0 < x < 1e-5}  and within {@code 1e-8} absolute
         * tolerance otherwise.
         *
         * @param x Argument.
         * @return digamma(x) to within {@code 1e-8} relative or absolute error whichever
         * is larger.
         */
        static double value(double x) {
            if (!Double.isFinite(x)) {
                // Function oscillates between infinite poles at integer values for
                // large negative x; the -infinity limit is undefined
                return x == Double.POSITIVE_INFINITY ? x : Double.NaN;
            }

            double digamma = 0;
            if (x < 0) {
                // Use reflection formula to fall back into positive values.
                digamma = -Math.PI / Math.tan(Math.PI * x);
                x = 1 - x;
            }

            if (x <= S_LIMIT) {
                // Use method 5 from Bernardo AS103, accurate to O(x).
                return digamma - GAMMA - 1 / x;
            }

            while (x < C_LIMIT) {
                digamma -= 1 / x;
                x += 1;
            }

            // Use method 4, accurate to O(1/x^8)
            final double inv = 1 / (x * x);
            //            1       1        1         1
            // log(x) -  --- - ------ + ------- - -------
            //           2 x   12 x^2   120 x^4   252 x^6
            digamma += Math.log(x) - 0.5 / x + inv * (F_M1_12 + inv * (F_1_120 + F_M1_252 * inv));

            return digamma;
        }
    }

    /**
     * Copy of Commons Numbers Trigamma from version 1.3.
     * This includes fixes applied before the 1.4 release to the validated domain (NUMBERS-219);
     * and to use the reflection formula (NUMBERS-209).
     */
    private static final class Trigamma13 {
        /** C limit. */
        private static final double C_LIMIT = 49;

        /** S limit. */
        private static final double S_LIMIT = 1e-5;
        /** Fraction. */
        private static final double F_1_6 = 1d / 6;
        /** Fraction. */
        private static final double F_1_30 = 1d / 30;
        /** Fraction. */
        private static final double F_1_42 = 1d / 42;

        /** Private constructor. */
        private Trigamma13() {
            // intentionally empty.
        }

        /**
         * Computes the trigamma function.
         *
         * <p>Special cases:
         * <ul>
         * <li>If the argument is infinity, then the result is 0.</li>
         * <li>If the argument is negative infinity, then the result is nan.</li>
         * <li>If the argument is nan, then the result is nan.</li>
         * </ul>
         *
         * @param x Argument.
         * @return trigamma(x) to within {@code 1e-8} relative or absolute error whichever is larger.
         */
        static double value(double x) {
            if (!Double.isFinite(x)) {
                // Function oscillates between infinite poles at integer values for
                // large negative x; the -infinity limit is undefined
                return x == Double.POSITIVE_INFINITY ? 0 : Double.NaN;
            }

            if (x <= 0) {
                // Use the reflection formula:
                // trigamma(x) + trigamma(1 - x) = pi^2 / sin^2(pi * x)
                // to fall back into positive values. Without this the increment
                // loop below does not terminate for large negative x: when
                // ulp(x) >= 2 the update x += 1 leaves x unchanged (or advances
                // a single step and then sticks) and x < C_LIMIT holds forever.

                // negative integers are poles
                if (Math.rint(x) == x) {
                    return Double.POSITIVE_INFINITY;
                }

                final double s = Math.sin(Math.PI * x);
                return Math.PI * Math.PI / (s * s) - value(1 - x);
            }

            if (x <= S_LIMIT) {
                return 1 / (x * x);
            }

            double trigamma = 0;
            while (x < C_LIMIT) {
                trigamma += 1 / (x * x);
                x += 1;
            }

            final double inv = 1 / (x * x);
            //  1     1       1       1        1
            //  - + ----- + ----- - ------ + ------
            //  x   2 x^2   6 x^3   30 x^5   42 x^7
            trigamma += 1 / x + 0.5 * inv + inv / x * (F_1_6 - inv * (F_1_30 + F_1_42 * inv));

            return trigamma;
        }
    }

    @ParameterizedTest
    @CsvSource({
        "Infinity, Infinity",
        "NaN, NaN",
        "-Infinity, NaN",
        // Pole errors
        "0, NaN",
        "-1, NaN",
        "-2, NaN",
    })
    void testDigammaEdgeCases(double x, double expected) {
        Assertions.assertEquals(expected, BoostDigamma.digamma(x));
    }

    @ParameterizedTest
    @MethodSource
    void testDigammaSpot(double x, double z, int ulp) {
        assertClose(BoostDigamma::digamma, x, z, ulp);
    }

    static Stream<Arguments> testDigammaSpot() {
        // Boost uses tolerance = 3
        // 4 fail at tolerance = 0
        final int tolerance = 1;
        return Stream.of(
            // Result computed using mpmath.digamma (version 1.4.1)
            Arguments.of(Double.MAX_VALUE, 709.78271289338399673222338991066, 0),
            // digamma spot tests extracted from
            // boost/libs/math/test/test_digamma.cpp
            Arguments.of(0.125, -8.3884926632958548678027429230863430000514460424495, tolerance),
            Arguments.of(0.5, -1.9635100260214234794409763329987555671931596046604, tolerance),
            Arguments.of(1, -0.57721566490153286060651209008240243104215933593992, tolerance),
            Arguments.of(1.5, 0.036489973978576520559023667001244432806840395339566, tolerance),
            Arguments.of(1.5 - 1.0 / 32, 0.00686541147073577672813890866512415766586241385896200579891429, tolerance),
            Arguments.of(2, 0.42278433509846713939348790991759756895784066406008, tolerance),
            Arguments.of(8, 2.0156414779556099965363450527747404261006978069172, tolerance),
            Arguments.of(12, 2.4426616799758120167383652547949424463027180089374, tolerance),
            Arguments.of(22, 3.0681430398611966699248760264450329818421699570581, tolerance),
            Arguments.of(50, 3.9019896734278921969539597028823666609284424880275, tolerance),
            Arguments.of(500, 6.2136077650889917423827750552855712637776544784569, tolerance),
            // negative values:
            Arguments.of(-0.125, 7.1959829284523046176757814502538535827603450463013, tolerance),
            Arguments.of(-10.125, 9.9480538258660761287008034071425343357982429855241, tolerance),
            Arguments.of(-10.875, -5.1527360383841562620205965901515879492020193154231, tolerance),
            // This fails at 1 ULP unless the half-integer case is handled.
            // Negative half-integer uses the reflection pi / tan(pi * 0.5) = pi * cos(pi * 0.5) -> 0.
            // In double precision pi/2 is inexact and the result is digamma(1 - x) + 1.92e-16.
            // This small addition can be added until digamma > 2 at digamma(-7.5) adding 1 ULP error.
            Arguments.of(-1.5, 0.70315664064524318722569033366791109947350706200623, tolerance),
            // Additional spot values from mpmath (1.4.1) digamma
            Arguments.of(-2.5, 1.1031566406452431872256903336679111, tolerance),
            Arguments.of(-3.5, 1.38887092635952890151140461938219681, tolerance),
            Arguments.of(-4.5, 1.61109314858175112373362684160441904, tolerance),
            Arguments.of(-5.5, 1.79291133039993294191544502342260085, tolerance),
            Arguments.of(-6.5, 1.9467574842460867880692911772687547, tolerance),
            Arguments.of(-7.5, 2.08009081757942012140262451060208803, tolerance),
            Arguments.of(-8.5, 2.19773787640294953316733039295502921, tolerance),
            Arguments.of(-9.5, 2.30300103429768637527259355084976605, tolerance),
            // Rational function on [1, 2]: final step g * (Y + p/q) in double precision
            // (2.1-2.2 ULP without an extended precision final step)
            Arguments.of(1.5882967569906148, 0.1159525342655217086365857280542475641406, tolerance),
            Arguments.of(1.730226406143045, 0.2322525229078082088990748166454814128415, tolerance),
            // Close to the positive root
            Arguments.of(1.4616321449646648, -0.000000000003578047729395772699064553926192420923517, tolerance),
            // x in (2, 10): shift to [1, 2] sums the terms 1/(x - k) of similar magnitude
            // (1.8-2.7 ULP when summed in double precision)
            Arguments.of(3.058731745030565, 0.9457176501751736002172735990203086959633, tolerance),
            Arguments.of(5.034709125765712, 1.513770354159386807697844617107361652138, tolerance),
            Arguments.of(6.204992761371327, 1.742615141227155177563515367792692438737, tolerance),
            Arguments.of(7.337513056475127, 1.923312013395165843022646849089774655071, tolerance),
            // x in (-1, 0): -1/x - 1/(1+x) cancel (2.5 ULP without the combined form)
            Arguments.of(-0.3984589580613406, 0.9746412986691154828204537721355532535158, tolerance),
            Arguments.of(-0.397932267506089, 0.9798687466638987244348124185688475542832, tolerance),
            // Reflection: 1 - x is inexact when it crosses a power of 2 (|x| just below 2^k).
            // The rounding changes the argument of the tan function close to a pole.
            Arguments.of(-1.0153041140782648, 65.7241582468747876102162191641443333504, tolerance),
            Arguments.of(-3.0000596363759082, 16769.54517077827915967121258555223641426, tolerance),
            Arguments.of(-31.011299410226325, 91.91340570996082184475317478348229100911, tolerance),
            Arguments.of(-127.02343928395966, 47.43458201865046289073703642259559061014, tolerance),
            // Reflection: pi / tan(pi t) for |t| close to 0.5 amplifies the argument rounding
            Arguments.of(-1.5349924719374979, 0.3734125839748951353815599164378496034296, tolerance),
            Arguments.of(-2.6274411741814756, -0.1852053315501487771530254121359465858901, tolerance),
            Arguments.of(-4.634293023580402, 0.2274206907207304348547554437060192042051, tolerance),
            Arguments.of(-14.707670557513858, 0.3217273895051233830827504020789444906781, tolerance),
            // Test cases from Rocco Romeo: Values near 0
            Arguments.of(Math.scalb(1.0, -100), -1.26765060022822940149670320537657721566490153286060651209008e30, tolerance),
            Arguments.of(-Math.scalb(1.0, -100), 1.26765060022822940149670320537542278433509846713939348790992e30, tolerance),
            // Values near 1
            Arguments.of(1.0, -0.577215664901532860606512090082402431042159335939923598805767, tolerance),
            Arguments.of(-1 + Math.scalb(1.0, -20), -1.04857557721314249602848739817764518743062133735858753112190e6, tolerance),
            Arguments.of(-1 - Math.scalb(1.0, -20), 1.04857642278181269259522681939281063878220298942888100442172e6, tolerance)
        );
    }

    @ParameterizedTest
    @EnumSource(value = TestCase.class, mode = Mode.MATCH_ANY, names = {".*DIGAMMA_.*"})
    @Order(1)
    void testDigamma(TestCase tc) {
        assertFunction(tc);
    }

    @ParameterizedTest
    @CsvSource({
        "Infinity, 0",
        "NaN, NaN",
        "-Infinity, NaN",
        // Pole errors
        "0, Infinity",
        "-1, Infinity",
        "-2, Infinity",
    })
    void testTrigammaEdgeCases(double x, double expected) {
        Assertions.assertEquals(expected, BoostTrigamma.trigamma(x));
    }

    @ParameterizedTest
    @MethodSource
    void testTrigammaSpot(double x, double z, int ulp) {
        assertClose(BoostTrigamma::trigamma, x, z, ulp);
    }

    static Stream<Arguments> testTrigammaSpot() {
        // Boost has no spot tests.
        // The Boost data covers integer x up to 500.
        // Supplement with some large real x.

        // Created using mpmath (1.14.1) polygamma
        // from mpmath import polygamma, mp
        // mp.pretty = True
        // def tri(x):
        //   print(f'Arguments.of({x}, {polygamma(1, x)}, tolerance),')
        final int tolerance = 1;
        return Stream.of(
            Arguments.of(123.45, 0.00813334272030528333111760362484, tolerance),
            Arguments.of(222.33, 0.00450794890925195733799541918749, tolerance),
            Arguments.of(322.33, 0.00310722802544591037240894139603, tolerance),
            Arguments.of(422.33, 0.00237062212663800648031668822254, tolerance),
            Arguments.of(722.33, 0.00138536752429675238049289841163, tolerance),
            Arguments.of(987.65, 0.00101301718531432031617733361854, tolerance),
            Arguments.of(10101, 9.90049996716169996339917355728e-05, tolerance),
            Arguments.of(125377, 7.97597635916378787167637896026e-06, tolerance),
            Arguments.of(356757, 2.8030323203623346759416706408e-06, tolerance),
            // Large x is very accurate (asymptotes ~ 1/x)
            Arguments.of(6786788.563, 1.47345105036028318762770453093e-07, 0),
            Arguments.of(12703812797.123, 7.87165251888650129685144629529e-11, 0),
            Arguments.of(1.23e+50, 8.13008130081300847073926230118e-51, 0),
            Arguments.of(1.23e+100, 8.13008130081300757704653639729e-101, 0),
            Arguments.of(1.23e+200, 8.13008130081300808406093381094e-201, 0),
            Arguments.of(1.23e+300, 8.13008130081300848952672063138e-301, 0),
            Arguments.of(1.23e+305, 8.13008130081300875278444339342e-306, 0),
            Arguments.of(1.23e+307, 8.13008130081300818593426624807e-308, 0),
            Arguments.of(1.23e+308, 8.13008130081300851573800567809e-309, 0),
            // No sub-normals can approach MIN_VALUE (4.9e-324)
            Arguments.of(Double.MAX_VALUE, 5.56268464626800407530763909489e-309, 0)
        );
    }

    /**
     * Compute the trigamma function using the Hurwitz zeta function {@code zeta(2, x)}.
     * This calls the implementation for positive or negative {@code x} directly (no
     * delegation, e.g. to the Riemann zeta function at {@code x = 1}).
     *
     * @param x Argument (not zero or a negative integer)
     * @return trigamma(x)
     */
    private static double zeta2(double x) {
        return x > 0 ?
            HurwitzZeta.zetaImp(2, x) :
            HurwitzZeta.zetaNegativeImp(2, x, Math.ceil(x));
    }

    @ParameterizedTest
    @EnumSource(value = TestCase.class, mode = Mode.MATCH_ANY, names = {".*TRIGAMMA_.*"})
    @Order(2)
    void testTrigamma(TestCase tc) {
        assertFunction(tc);
    }

    /**
     * Test the function is monotonic around the points where the evaluation changes method
     * for {@code x > 0}: the pole term for {@code x < 2^-30}; the shift of {@code (0, 1)} to
     * {@code [1, 2]}; and the rational function intervals. The function is decreasing.
     *
     * @param x Point where the evaluation method changes.
     */
    @ParameterizedTest
    @ValueSource(doubles = {0x1.0p-30, 1, 2, 4})
    void testTrigammaMonotonicPositive(double x) {
        assertMonotonic(x, false);
    }

    /**
     * Test the function is monotonic around the points where the evaluation changes method
     * for {@code x < 0}: the pole term for {@code u = x - ceil(x) > -2^-30} (below the pole at
     * {@code -n}, increasing) and for {@code 1 + u < 2^-30} (above the pole at {@code -n-1},
     * decreasing).
     *
     * @param n Pole at {@code -n}.
     */
    @ParameterizedTest
    @ValueSource(ints = {0, 1, 2, 63, 16383})
    void testTrigammaMonotonicNegative(int n) {
        final double t = 0x1.0p-30;
        assertMonotonic(-n - t, true);
        assertMonotonic(-n - 1 + t, false);
    }

    /**
     * Assert the function is monotonic in a window of +/-64 ulp around x.
     *
     * <p>The function value changes by less than 1 ulp per ulp of {@code x} in some regions;
     * a result with an error of 1 ulp may then be out of order with a neighbour. This checks
     * a small window around a method switch for a discontinuity. The window must not contain
     * a pole.
     *
     * @param x Point where the evaluation method changes.
     * @param increasing True if the function is increasing at x.
     */
    private static void assertMonotonic(double x, boolean increasing) {
        final int k = 64;
        double v = x;
        for (int i = 0; i < k; i++) {
            v = Math.nextDown(v);
        }
        double prev = BoostTrigamma.trigamma(v);
        for (int i = 0; i < 2 * k; i++) {
            v = Math.nextUp(v);
            final double y = BoostTrigamma.trigamma(v);
            final double x0 = v;
            final double y0 = prev;
            if (increasing) {
                Assertions.assertTrue(y >= y0, () -> "Not increasing at " + x0 + ": " + y0 + " > " + y);
            } else {
                Assertions.assertTrue(y <= y0, () -> "Not decreasing at " + x0 + ": " + y0 + " < " + y);
            }
            prev = y;
        }
    }

    /**
     * Assert the function is close to the expected value.
     *
     * @param fun Function
     * @param x Input value
     * @param expected Expected value
     * @param tolerance the tolerance
     */
    private static void assertClose(DoubleUnaryOperator fun, double x, double expected, int tolerance) {
        final double actual = fun.applyAsDouble(x);
        TestUtils.assertEquals(expected, actual, tolerance, null, () -> Double.toString(x));
    }

    /**
     * Assert the function using extended precision.
     *
     * @param tc Test case
     */
    private static void assertFunction(TestCase tc) {
        // Skip testing old functions
        if (reporting < 0 && tc.name().startsWith("T_")) {
            return;
        }
        final TestUtils.ErrorStatistics stats = new TestUtils.ErrorStatistics();
        try (DataReader in = new DataReader(tc.getFilename())) {
            while (in.next()) {
                try {
                    final double x = in.getDouble(0);
                    final BigDecimal expected = in.getBigDecimal(1);
                    final double actual = tc.getFunction().applyAsDouble(x);
                    TestUtils.assertEquals(expected, actual, tc.getTolerance(), stats::add,
                        () -> tc + " x=" + x);
                } catch (final NumberFormatException ex) {
                    Assertions.fail("Failed to load data: " + Arrays.toString(in.getFields()), ex);
                }
            }
        } catch (final IOException ex) {
            Assertions.fail("Failed to load data: " + tc.getFilename(), ex);
        }

        assertRms(tc, stats);
    }

    /**
     * Assert the Root Mean Square (RMS) error of the function is below the allowed
     * maximum for the specified TestError.
     *
     * @param te Test error
     * @param stats Error statistics
     */
    private static void assertRms(TestError te, TestUtils.ErrorStatistics stats) {
        final double rms = stats.getRMS();
        debugRms(te.toString(), stats.getMaxAbs(), rms, stats.getMean(), stats.size());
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
     */
    private static void debugRms(String name, double maxAbsUlp, double rmsUlp, double meanUlp, int size) {
        if (reporting < 0) {
            return;
        }
        // CHECKSTYLE: stop regexp
        System.out.printf("%-35s   max %12.6g   RMS %10.6g   mean %14.6g  n %4d%n",
            name, maxAbsUlp, rmsUlp, meanUlp, size);
    }
}
