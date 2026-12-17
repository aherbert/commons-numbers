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

import java.util.SplittableRandom;
import org.apache.commons.numbers.core.DD;
import org.apache.commons.numbers.gamma.TestUtils.ErrorStatistics;
import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.MethodOrderer;
import org.junit.jupiter.api.Order;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.TestMethodOrder;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

/**
 * Test the extended precision {@code (x+n)^z} power function for use in the Hurwitz zeta function.
 *
 * <p>The function in the {@link HurwitzZeta} class only supports {@code a + n > 1}.
 * It is also limited to {@code |z| < 350} by the single-term threshold for large {@code s}.
 */
@TestMethodOrder(MethodOrderer.OrderAnnotation.class)
class PowXPNTest {
    /** Limit on |z| for the final implementation in the zeta function. This is the
     * threshold for large s where only the first term is computed:
     * {@code HurwitzZeta.SINGLE_TERM_S}. */
    private static final double FINAL_Z_LIMIT = 350;

    // Collect error statistics

    /** Error of Math.pow when (x+n) is exact. Should be below 1 ulp. */
    private static final TestUtils.ErrorStatistics ERROR_POW = new TestUtils.ErrorStatistics();
    /** Error of Math.pow when (x+n) is inexact. Can be very high. */
    private static final TestUtils.ErrorStatistics ERROR_POW_PN = new TestUtils.ErrorStatistics();
    /** Error of Math.pow when (x+n) is inexact and the result was within 1 ulp. Used to
     * compare to the rounding performed by the extended precision version. */
    private static final TestUtils.ErrorStatistics ERROR_POW_1ULP = new TestUtils.ErrorStatistics();
    /** Error of extended precision power function. */
    private static final TestUtils.ErrorStatistics ERROR_POW_XPN = new TestUtils.ErrorStatistics();
    /** Error of extended precision power function when Math.pow was within 1 ulp. */
    private static final TestUtils.ErrorStatistics ERROR_POW_XPN_1ULP = new TestUtils.ErrorStatistics();
    /** Error of Math.pow when (x+n) is not 1. Can be very high. */
    private static final TestUtils.ErrorStatistics ERROR_POW_NOT_1 = new TestUtils.ErrorStatistics();

    /**
     * Test the limit of the Taylor series used in the extended precision power function.
     *
     * <p>This tests the Taylor series of 2 terms for {@code (1 + t)^z - 1}, against
     * a expm1/log1p implementation. The series is valid up to |z| ~ 2^26.
     * If the series is extended to 3 terms the threshold rises from 2^26 to 2^36.
     * The max error is still ~2 ulp and the RMS stays around the same 0.7 level.
     * The threshold of 2^26 is conservative and this test can pass if the level is
     * 2^28, depending on the RNG output. Consistent failures occur at 2^29. A seeded
     * RNG is used for stable builds.
     *
     * <p>Note that the power argument is not expected to be large.
     * The practical use case for the function in Zeta is for an exponent {@code |s| < 350}.
     * The test also compares a 1 term series for {@code (1 + t)^z}. This is enough for
     * the final zeta use case.
     */
    @Test
    void testExtPowThreshold() {
        final SplittableRandom rng = new SplittableRandom(45676876442374L);
        final TestUtils.ErrorStatistics stats1 = new TestUtils.ErrorStatistics();
        final TestUtils.ErrorStatistics stats2 = new TestUtils.ErrorStatistics();
        final int maxB = 26;
        // Test z using powers of 2 to fully explore the range [1, LIMIT)
        for (int b = 0; b < maxB; b++) {
            final double threshold = -Math.scalb(1.0, b);
            for (int i = 0; i < 100; i++) {
                // The round-off in +/- [0, eps)
                final double t = (0.5 - rng.nextDouble()) * 0x1p-52;
                Assertions.assertTrue(Math.abs(t) < 0x1p-53);
                final double z = rng.nextDouble() * threshold;
                // (1 + t)^z - 1 = expm1(log1p(t) * z) = expm1(t * z) when t is < 2^-52.
                final double expected = Math.expm1(Math.log1p(t) * z);
                // Taylor series: (1 + t)^z = 1 + zt + z(z-1)t^2/2! + z(z-1)(z-2)t^3/3! + ...
                // for |t| < 1 and real z
                // 1-term version
                final double actual1 = z * t;
                // 2-term version
                final double actual2 = z * t * (1 + (z - 1) * t * 0.5);
                // 3-term version
                // final double actual = z * t * (1 + (z - 1) * t * 0.5 * (1 + (z - 2) * t * 0.3333333333333333));

                if (Math.abs(z) < 350) {
                    // This tests the approximation to (1 + t)^z.
                    // This is the actual use case for the zeta function:
                    // (s+ss)^z = s^z * (1+t)^z with t = ss/s and |t| <= 2^-53.
                    // The addition of 1 reduces the relative error of the
                    // truncated Taylor series and the absolute error is 1 ULP.
                    TestUtils.assertEquals(1 + expected, 1 + actual1, 1, stats1::add,
                        () -> String.format("z=%s, t=%s", z, t));
                }
                // This tests the approximation to (1 + t)^z - 1.
                // Some failures at 2/3 ULP depending on the RNG.
                TestUtils.assertEquals(expected, actual2, 2, stats2::add,
                    () -> String.format("z=%s, t=%s", z, t));
            }
        }
        Assertions.assertTrue(stats1.getRMS() < 0.7, () -> Double.toString(stats1.getRMS()));
        Assertions.assertTrue(stats2.getRMS() < 0.7, () -> Double.toString(stats2.getRMS()));
    }

    @ParameterizedTest
    @CsvSource({
        // mpmath version 1.4.1
        // from mpmath import power, mp, mpf
        // mp.pretty = True; mp.dps = 30
        // import random
        // for b in [0, 1, 2, 3, 4]:
        //   for i in range(10):
        //     x, y, z = random.random(), random.randint(1, 9), -random.uniform(1, 2)*2**b
        //     print(f'"{x}, {y}, {z}, {mp.power(mpf(x) + mpf(y), z)}",')
        "0.8967729873816368, 5, -1.6835546406097568, 0.0504229831513830078382284502922",
        "0.6813680496625345, 4, -1.4323271109117979, 0.109599073571517284723367371434",
        "0.15957111962929327, 3, -1.5040299185863266, 0.177232896878715036284091730209",
        "0.6274762006071, 2, -1.8900832371708143, 0.16107819854397531562468793418",
        "0.15835093350103202, 8, -1.8105305390080373, 0.0223622782357583436150526476962",
        "0.4020863325429441, 8, -1.9460205265156678, 0.0158899910202388709972855269772",
        "0.027206299967774683, 7, -1.3487737859632958, 0.0720911057995967084088190218744",
        "0.2114182804277419, 9, -1.6170554352797573, 0.0275823068722209610999281694504",
        "0.7544610759032985, 5, -1.315519083586279, 0.100045917270340348530929277985",
        "0.8921409978504445, 8, -1.2132694959818489, 0.0705666589217701488242734398135",
        "0.4654491288553382, 2, -2.289586863934508, 0.1266834731010717058657923331",
        "0.4436892581835531, 7, -3.5262279185435896, 0.000843093977418368485525042447597",
        "0.08676426129231507, 2, -2.6533108245033152, 0.142016169833697526948579073763",
        "0.9817827670033764, 4, -2.8458842299469387, 0.0103591383991516513477974616357",
        "0.873117528079184, 1, -3.326452985581693, 0.123972468620333398133689669714",
        "0.3567206566799368, 9, -2.3635406177955227, 0.00506652016510339424619581920548",
        "0.5838798513149249, 5, -2.084813610295052, 0.0277189979098831710732739418813",
        "0.23098502217341754, 8, -3.912197988780085, 0.000262162919372284302454773427694",
        "0.9153539243770782, 3, -2.1627117171368573, 0.0522404797936984487211733758968",
        "0.20019785769492826, 3, -2.0084425246699986, 0.0966899580599961987380126156015",
        "0.9351316762425306, 1, -4.211509518101879, 0.0620177359699540807659043730553",
        "0.7468381375280576, 3, -4.953130039553916, 0.00144066495635376975729377045573",
        "0.5624227512181915, 7, -6.654791287968949, 1.42132945172462221431994470653e-06",
        "0.5961152345510518, 1, -6.814195540754605, 0.0413314405086557436168062823658",
        "0.8503191145015174, 8, -4.056455385943806, 0.000144113062411118320373390114826",
        "0.8281902580758295, 8, -6.554861857003606, 6.30872760258769986034209042411e-07",
        "0.33961868190419264, 4, -6.130668257509003, 0.000123593574596111610566299338884",
        "0.2323618875805521, 3, -4.708907767269781, 0.00398765356220288172915136349508",
        "0.8553502660262496, 9, -4.099931361857671, 8.43359499875100413249661539051e-05",
        "0.7842919145273811, 2, -6.524361482095172, 0.00125464282914482518133698633117",
        "0.6741388432726885, 9, -13.55898876995823, 4.32607131584136980549794158646e-14",
        "0.92667845521276, 8, -15.27695267340874, 2.99471515717937876797479313646e-15",
        "0.11171434317842655, 1, -8.006278653034787, 0.428317238074598940005185516952",
        "0.1442627935209828, 5, -9.855493492422891, 9.76246209036406493999630963383e-08",
        "0.5815006036710888, 8, -11.094949031943713, 4.38695786563372636969677849668e-11",
        "0.2266772900180679, 9, -13.80626483771978, 4.74600922920426809114450670609e-14",
        "0.32108967780741415, 4, -8.07095053037433, 7.41580127655544308200314595677e-06",
        "0.6975178280336111, 5, -10.413054615313133, 1.35208379857343151464809899542e-08",
        "0.7623634016395487, 8, -9.285346491599615, 1.76780754806086490498540057253e-09",
        "0.7071088650526037, 7, -15.970695628089075, 6.85055726814425650771424877154e-15",
        "0.7544057018807351, 1, -21.25607563717859, 6.46775579784547243769832095937e-06",
        "0.9602830021196862, 5, -25.9865225545419, 7.13690158981107341550766046314e-21",
        "0.44810426047873697, 9, -28.816434364044508, 7.83509253492022613205240948544e-29",
        "0.3428222124829583, 8, -17.70823799908463, 4.84362289444936682642537054766e-17",
        "0.434898437319612, 7, -21.888883474427146, 8.48715567452197979598585948074e-20",
        "0.6604608169814894, 6, -29.829138446741, 2.72632036946382894852622877915e-25",
        "0.5644609072621231, 9, -28.95153638762003, 4.05855984522902712275434148899e-29",
        "0.4768905656467315, 7, -30.596639219471125, 1.84957967284753363187059400419e-27",
        "0.25493581216338623, 2, -28.58794856737284, 8.02819866165411541339754454829e-11",
        "0.9112765515000535, 6, -30.599996030403638, 2.03948364812262740818278983803e-26",
        // Extend z towards the single-term limit for large s (|z| < 350).
        // random.seed(350)
        // for i in range(20):
        //   x, y, z = random.random(), random.randint(1, 9), -random.uniform(32, 350)
        //   print(f'"{x}, {y}, {z}, {mp.power(mpf(x) + mpf(y), z)}",')
        "0.8899424699165775, 3, -159.690535850998, 6.18953067650371211007225612752e-95",
        "0.6706891008699155, 6, -342.46196281798893, 5.66088531842778086939394694166e-283",
        "0.7538950725754537, 3, -322.19791285379125, 7.99939224037509871975988181782e-186",
        "0.4887759216822891, 3, -186.57626949336756, 5.62447336576363354787671050525e-102",
        "0.2359912765811757, 4, -124.49338048561177, 8.87657716800067404121555858848e-79",
        "0.3842014747342245, 8, -228.18132709819392, 1.91991677904368306223032270434e-211",
        "0.4911099110934508, 3, -248.35294732370775, 1.42366899322263206419760452327e-135",
        "0.42901245307222735, 9, -152.9296007657407, 9.4465156679949021663401950873e-150",
        "0.6076964972365018, 3, -317.78024675400206, 8.38136532383834988693989935937e-178",
        "0.3024274066269538, 6, -149.86180548917642, 1.5286560916979251135577504454e-120",
        "0.6882584608515814, 7, -329.67043131560206, 9.30485180609484547257068386424e-293",
        "0.18893271486628482, 3, -319.6933660592587, 9.72570000114462260110958160245e-162",
        "0.14460337894717423, 4, -49.57802215111951, 2.43453096060627421004603947947e-31",
        "0.6591636106133928, 9, -279.21340049395167, 9.81039912465679374649731847506e-276",
        "0.23965604612893254, 7, -47.1826217191897, 2.73057405285488804546975667773e-41",
        "0.4222598253557711, 5, -46.83488411435409, 4.11859974525833698062847549977e-35",
        "0.2962190174692687, 8, -254.6651328027855, 9.84576815891320419217572667386e-235",
        "0.6836471555057574, 6, -213.4774650848922, 7.55450950469950132385985886267e-177",
        "0.0854164175879909, 7, -115.36738399353565, 7.86268274792312743878786336704e-99",
        "0.7948373516842757, 7, -202.4934672243211, 2.5995418840369890552010715721e-181",
    })
    @Order(1)
    void testPowxpn(double x, int n, double z, double expected) {
        // Check data is suitable for the zeta use case.
        // We expand the range to include x == -1 and x + n == 0 to check edge cases.
        Assertions.assertTrue(x > 0, "x should be > 0");
        Assertions.assertTrue(n >= 1, "n should be >= 1");
        Assertions.assertTrue(x + n >= 0 && Double.isFinite(x + n), "(x+n) should be > 0 and finite");
        Assertions.assertTrue(z < -1 && z > -FINAL_Z_LIMIT, () -> "z should be < -1 and > -" + FINAL_Z_LIMIT);

        // Math.pow is not expected to be ulp exact for all cases.
        // When it is we collect the error separately to obtain the RMS for this subset.
        final double lo = DD.ofSum(x, n).lo();
        final long stdUlp;
        if (lo == 0) {
            // Expect standard pow to be 1 ulp (it approaches 0 ulp RMS)
            stdUlp = TestUtils.assertEquals(expected, Math.pow(x + n, z), 1,
                ERROR_POW::add, () -> String.format("pow(%s + %d, %s)", x, n, z));
        } else {
            // Skip edge cases of x+1 == 1 which have round-off for standard pow
            final double xpn = x + n;
            if (xpn == 1) {
                // Flag to ignore
                stdUlp = Long.MAX_VALUE;
                // Check the edge case is correct
                // Expected 1 +/= tiny. nextAfter requires the direction > start so scale by 2.
                final double xx = Math.nextAfter(1.0, 2 * Math.signum(lo));
                if (expected == 0 || expected == Double.POSITIVE_INFINITY) {
                    Assertions.assertEquals(expected, Math.pow(xx, z));
                }
            } else {
                // Note: This can be very wrong if the powxpn method is extended to support
                // large exponents. The zeta use case limits the exponent to ~350 and errors
                // reach hundreds of ULP.
                stdUlp = TestUtils.assertEquals(expected, Math.pow(xpn, z), 160,
                    ERROR_POW_PN::add, () -> String.format("pow(%s + %d, %s)", x, n, z));
            }
        }
        // Always 1 ulp
        final double actual = HurwitzZeta.extPowxpn(x, n, z);
        final long extUlp = TestUtils.assertEquals(expected, actual, 1,
            ERROR_POW_XPN::add, () -> String.format("powxpn(%s, %d, %s)", x, n, z));

        // To check the extended precision function is better than Math.pow
        if (Math.abs(stdUlp) <= 1) {
            ERROR_POW_1ULP.add(stdUlp);
            ERROR_POW_XPN_1ULP.add(extUlp);
        }

        // Collect error statistics to compare to Math.pow.
        // Ignore edge case where x+1 == 1 with round-off.
        if (stdUlp != Long.MAX_VALUE) {
            ERROR_POW_NOT_1.add(stdUlp);
        }
    }

    @Test
    @Order(2)
    void testExtPowRMS() {
        // The Math.pow function is very accurate when there is no round-off
        Assertions.assertTrue(ERROR_POW.getRMS() < 0.25, () -> formatError(ERROR_POW));
        // Case are increasingly wrong with larger z using Math.pow(x+n, z) when there is round-off.
        // The final implementation domain is limited to |z| < 350 where Math.pow errors are smaller.
        Assertions.assertTrue(ERROR_POW_PN.getRMS() > 35, () -> formatError(ERROR_POW_PN));
        // This set ignores the x+1 = 1 cases.
        Assertions.assertTrue(ERROR_POW_NOT_1.getRMS() > 30, () -> formatError(ERROR_POW_NOT_1));

        // Extended precision is ulp accurate for all x+n cases
        Assertions.assertTrue(ERROR_POW_XPN.getRMS() < 0.5, () -> formatError(ERROR_POW_XPN));

        // Where Math.pow was ulp accurate, the extended precision lowered the RMS.
        // Note there are some cases where Math.pow is closer to the correct result
        // but on average the extended precision method is closer.
        Assertions.assertTrue(ERROR_POW_XPN_1ULP.getRMS() < ERROR_POW_1ULP.getRMS() * 0.75,
            () -> formatError(ERROR_POW_XPN_1ULP) + " vs " + formatError(ERROR_POW_1ULP));
    }

    /**
     * Format the error statistics to a string.
     *
     * @param error the error statistics
     * @return the string
     */
    private static String formatError(ErrorStatistics error) {
        // Ignore the mean
        return String.format("max=%s; rms=%s", error.getMaxAbs(), error.getRMS());
    }
}
