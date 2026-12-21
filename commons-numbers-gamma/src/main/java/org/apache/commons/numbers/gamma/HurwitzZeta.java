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

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.apache.commons.numbers.core.DD;
import org.apache.commons.numbers.core.DDMath;

/**
 * <a href="https://en.wikipedia.org/wiki/Hurwitz_zeta_function">
 * Hurwitz zeta</a> function.
 *
 * <p>\[ \zeta(s, a) = \sum_{k=0}^\infty \frac{1}{(k+a)^s} \]
 *
 * <p>The function is formally defined for complex variable \( s \) with \( \mathrm{Re}(s) \gt 1 \)
 * and real \( a \ne 0, -1, -2, \ldots, -n \). This series is absolutely convergent for the given
 * values of \( s \) and \( a \). Note the special case \( zeta(s, 1) \) is the
 * {@link RiemannZeta Riemann zeta} function. This implementation uses real-valued \( s \gt 1 \).
 *
 * <p>The implementation is performed by spitting the integral into two parts and using
 * the Euler-Maclaurin formula to approximate the second integral \( \mathrm{I} + \mathrm{T} + \mathrm{R} \)
 * with a continuous integral \( \mathrm{I} \), a tail \( \mathrm{T} \), and a residual error term
 * \( \mathrm{R} \) (not computed).
 *
 * <p>\[ \begin{aligned}
 * \zeta(s, a) &amp;= \sum_{k=0}^{N-1} \frac{1}{(k+a)^s} + \sum_{k=N}^\infty \frac{1}{(k+a)^s} \\
 *            &amp;= \mathrm{S} + \left[ \mathrm{I} + \mathrm{T} + \mathrm{R} \right] \\
 * \mathrm{I} &amp;= \int_N^\infty \frac{1}{(a+t)^s} dt = \frac{(a+N)^{1-s}}{s-1} \\
 * \mathrm{T} &amp;= \frac{1}{(a+N)^s} \left( \frac{1}{2} + \sum_{k=1}^M \frac{B_{2k}}{2k!} \frac{(s)_{2k-1}}{(a+N)^{2k-1}} \right) \\
 * \mathrm{R} &amp;= - \int_N^\infty \frac{\tilde{B}_{2M}(t)}{2M!} \frac{(s)_{2M}}{(a+t)^{s+2M}} dt \end{aligned} \]
 *
 * <p>\( B_{2k} \) is a Bernoulli number; \( \tilde{B}_{2M}(t) \) is a generalized Bernoulli number;
 * and \( (s)_n \) is the rising factorial Pochammer function:
 *
 * <p>\[ (s)_n = \prod_{i=0}^{n-1} (s+i) \]
 *
 * <p>These formulas for the real-valued \( s \) are provided in Johansson (2015) as
 * equations 5-9. The implementation omits the residual term \( \mathrm{R} \).
 *
 * <p>For positive \( a \) the number of terms \( N \) is chosen dynamically. The
 * terms \( \mathrm{I} + \mathrm{T} \) are written as
 * \( (a+N)^{1-s} \left[ \frac{1}{s-1} + \frac{1}{2(a+N)} + \sum_{k=1}^M c_k \right] \)
 * where the bracket does not require a power function. Starting from \( N = 0 \) the
 * bracket is evaluated if the correction terms \( c_k \) converge within \( M \) terms;
 * otherwise the next term of the sum \( \mathrm{S} \) is added. This minimises the
 * number of power function evaluations. The sum \( \mathrm{S} \) also stops if the
 * remaining terms are negligible.
 *
 * <p>Negative \( a \) is supported for integer \( s \). With \( u = a - \lfloor a \rfloor \)
 * the function is evaluated using the terms either side of zero:
 *
 * <p>\[ \begin{aligned}
 * \zeta(s, a) &amp;= C_s(u) - (-1)^s \zeta(s, 1-a) \\
 * C_s(u) &amp;= \sum_{n=-\infty}^\infty \frac{1}{(u+n)^s} = \zeta(s, u) + (-1)^s \zeta(s, 1-u) \end{aligned} \]
 *
 * <p>For even \( s \) all terms are positive. For odd \( s \) the terms either side of zero
 * have opposite signs and the result cancels when \( a - \lceil a \rceil \to -\frac{1}{2} \)
 * and close to a root of the function. The largest terms are computed in double-double
 * precision and the remaining terms in double precision; the result is accepted if a bound
 * on its error is within the precision of a double. For odd \( s \) the differences of the
 * terms either side of zero are computed without cancellation, so only the cancellation
 * between their sum and \( \zeta(s, 1-a) \) remains. If the error bound is too large the
 * result is computed in double-double precision. The cost of the function therefore
 * depends on the cancellation: most arguments are evaluated in double precision.
 *
 * <p>Total cancellation is handled using the identity:
 *
 * <p>\[ \zeta(s, -\frac{1}{2} - n) = \zeta(s, n + \frac{3}{2}) \]
 *
 * <p>for \( s = 3, 5, 7, \ldots \) and \( n = 0, 1, 2, \ldots \).
 *
 * <p>The function is extremely sensitive to small changes in input for large \( s \) and
 * negative \( a \). For odd \( s \) the function changes rapidly from \( -\infty \) to
 * \( \infty \) somewhere between each negative integer \( a \) close to the half-integer midpoint.
 * For even \( s \) the function is \( \infty \) at each negative integer and may be finite
 * in between. For these reasons results should be treated with caution when \( s \)
 * is large and \( a \) negative.
 *
 * <p>References
 * <ol>
 * <li>Johansson (2015)
 * Rigorous high-precision computation of the Hurwitz zeta function and its derivatives
 * <a href="https://link.springer.com/article/10.1007/s11075-014-9893-1">Numerical Algorithms (69) 253–270</a></li>
 * <li><a href="https://en.wikipedia.org/wiki/Hurwitz_zeta_function">Hurwitz zeta function (Wikipedia)</a></li>
 * <li><a href="https://en.wikipedia.org/wiki/Euler%E2%80%93Maclaurin_formula">Euler–Maclaurin formula (Wikipedia)</a></li>
 * <li><a href="https://en.wikipedia.org/wiki/Bernoulli_number">Bernoulli number (Wikipedia)</a></li>
 * <li><a href="https://en.wikipedia.org/wiki/Falling_and_rising_factorials">Rising and falling factorials (Wikipedia)</a></li>
 * </ol>
 *
 * @see RiemannZeta
 * @since 1.4
 */
public final class HurwitzZeta {
    /**
     * Maximum number of terms N of the series summation S.
     *
     * <p>N is chosen dynamically. At this limit the Euler-Maclaurin tail is used without
     * a convergence requirement; with {@link #M} terms this does not occur on the
     * reference data (the maximum observed N is 7).
     */
    private static final int MAX_N = 9;
    /**
     * Maximum number of correction terms M of the Euler-Maclaurin tail.
     *
     * <p>The correction terms do not require a power function. A larger M allows
     * a smaller N. The error does not increase with the number of terms used.
     */
    private static final int M = 16;
    /** Relative convergence threshold for the Euler-Maclaurin correction terms and the
     * remainder of the series sum. Equal to 2^-56. */
    private static final double CONVERGED = 0x1.0p-56;
    /** Minimum ratio of the sum {@code S_k} to the Euler-Maclaurin tail
     * {@code x^(1-s) * bracket} to use the estimate {@code x^(1-s) = x * x^-s}: the
     * estimate is used if {@code tail * ratio < S_k}. A ratio of 3 is equivalent to a tail
     * share of the result below 1/4. Otherwise {@code x^(1-s)} is computed with a power
     * function, unless the mantissa product of the estimate carries. The relative error
     * of the estimate is the relative error of {@code x^-s}; it is reduced in the result
     * by the tail share {@code tail / (S_k + tail)}. */
    private static final double MIN_SUM_TAIL_RATIO = 3;
    /** Threshold for a negligible first correction term relative to the convergence
     * threshold. The bracket then requires no correction terms and supports any
     * {@code a} without overflow. Equal to 2^-50. */
    private static final double NEGLIGIBLE_C1 = 0x1.0p-50;
    /** Maximum magnitude of {@code w = (1-s) ln x} to compute {@code x^(1-s)} as the
     * double-double {@code 1 + expm1(w)}: in the Euler-Maclaurin exit when the tail
     * dominates, and in the N=0 evaluation (zetaEm0). Near the pole {@code s = 1} the power
     * is close to 1 and rounding it to a double loses the information in
     * {@code x^(1-s) - 1 ~ (1-s) ln x}, which determines the O(1) part of the result
     * {@code x^(1-s) / (s-1)}. */
    private static final double POLE_W = 0.5;
    /** Bound to skip the logarithm for the test {@code |w| < POLE_W}: with
     * {@code x in [2^e, 2^(e+1))} and {@code m = e} if {@code e >= 0} or {@code -e-1} if
     * {@code e < 0}, then {@code |ln x| >= m ln 2}, so {@code |w| > POLE_W} if
     * {@code (s-1) m > POLE_W / ln 2 = 0.72135}. Rounded up as a margin for rounding. */
    private static final double POLE_SKIP = 0.7214;
    /** Threshold used when {@code a < 1} where {@code a^-s} == zeta(s, a) with the smallest supported
     * {@code s = 1 + 2^-52}. Set using zeta(s, 1) * 2^54. No possible evaluation of
     * all remaining terms for any s could be added to {@code a^-s} when {@code a < 1}.
     *
     * <p>Approximately equal to 2^106 thus remaining terms (all less than 1) cannot be added in
     * double-double precision. */
    private static final double LARGE_T0 = 8.11296384146066920939820185959e+31;
    /** Asymptotic threshold for large {@code s} when {@code a < 0}.
     * Used when any possible {@code [0.5+/-ulp(a)]^-s - [0.5-/+ulp(a)]^-s} will overflow.
     * Using extended precision this is finite: {@code (0.5-2^-54)^-1065 - (0.5+2^-54)^-1065}.
     * Note that {@code 0.5^-1024} overflows and at least one term uses {@code x < 0.5}.
     * So 0.5 values separated by more than +/- 2^-54 will also overflow. */
    private static final int LARGE_S = 1067;
    /** ln(2). */
    private static final double LN2 = Math.log(2);
    /** Natural log of 2^1025: threshold for the overflow of the negative zeta result. */
    private static final double OVERFLOW_LOG = 1025 * LN2;
    /** Negative a: required precision of the result in bits (before the final rounding) for
     * the double precision evaluation. */
    private static final double NEGATIVE_BITS = 53;
    /** Negative a: maximum number of negative terms (a+k)^-s to sum directly. Above this the
     * negative terms are computed using a difference of zeta functions. */
    private static final int MAX_DIRECT = 16;
    /** Maximum exponent of the scale for the leading pair when combined with the rest in
     * {@link #zetaNegativeDoubleScaled}: the pair (magnitude < 2) times 2^1000 cannot overflow. */
    private static final int SCALED_D_MAX = 1000;
    /** Relative threshold for a negligible rest in {@link #zetaNegativeDoubleScaled}. Below
     * the error budget: a dropped rest of 2^-53 of the result can change the rounding. */
    private static final double NEG_REST_NEGLIGIBLE = 0x1.0p-60;
    /** Double-double zeta: maximum number of terms N of the series summation S.
     * At this limit the Euler-Maclaurin tail is used without a convergence requirement;
     * with {@link #DD_M} terms this does not occur (a tail convergence model on the integer
     * s domain at {@link #DD_CONVERGED} requires N = 12). */
    private static final int DD_MAX_N = 12;
    /** Double-double zeta: maximum number of correction terms M of the Euler-Maclaurin tail. */
    private static final int DD_M = 40;
    /** Double-double zeta: relative convergence threshold for the Euler-Maclaurin correction
     * terms. */
    private static final double DD_CONVERGED = 0x1.0p-109;
    /** Joint pass: maximum |z| = s |log1p(delta)| for the expm1 form of a pair difference. */
    private static final double JOINT_Z = 1;
    /** Joint pass: maximum |z| for the double-double series form of the leading pair. */
    private static final double JOINT_Z0 = 0.5;
    /** Joint pass: maximum number of Euler-Maclaurin correction terms. */
    private static final int JOINT_M = 16;
    /** Joint pass: maximum number of negative terms {@code m = ceil(|a|)} for the truncated form
     * {@code zeta(s, a) = sum_{k<m} g(k) + zeta(s, u+m)}. */
    private static final int JOINT_TRUNCATE_M = 12;
    /** Joint pass: log of the relative threshold for a negligible remainder (2^-60). */
    private static final double JOINT_LOG_NEGLIGIBLE = -60 * LN2;
    /** Tail position K of the double-double joint pass fallback. */
    private static final int JOINT_DD_K = 12;
    /** Relative stop for the double-double joint pass (series, tail and remainder). */
    private static final double JOINT_DD_EPS = 0x1.0p-110;
    /** 1/2. */
    private static final double HALF = 0.5;
    /** Downscale to use on the final sum.
     * Equal to 2^-106 */
    private static final double DOWNSCALE_106 = 0x1.0p-106;
    /** Upscale to use on the initial probability tail term (always below 1).
     * Multiplicative inverse of Double.MIN_NORMAL: 2^1022. */
    private static final double UPSCALE_1022 = 0x1.0p1022;
    /** Upscale for the half power of a split power term {@code t = h * 2^1022 * h}:
     * {@code (h * 2^511)^2 = t}. Equal to 2^511. */
    private static final double UPSCALE_511 = 0x1.0p511;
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
    /** The minimum deviation from {@code x=1} to use {@code Math.pow(x, y)} when
     * {@code |y| > SAFE_POW_Y}. Below this threshold a helper function is used to
     * compute {@code (1 + (x-1))^y}. The {@code Math.pow} error occurs for
     * {@code |x-1| < 2^-20} with a lower limit of {@code ~1.65e-7} for {@code x > 1}
     * and {@code 2^-24} for {@code x < 1}. */
    private static final double SAFE_DEVIATION_FROM_1 = 0x1.0p-20;
    /** The maximum magnitude of {@code y} to use {@code Math.pow(x, y)} for any {@code x}.
     * Above this threshold a helper function is used to compute {@code x^y} when
     * {@code x} is close to 1. This is the threshold for the large {@code |y|}
     * branch of the fdlibm pow algorithm that contains the error. */
    private static final double SAFE_POW_Y = 0x1.0p31;
    /** High part of ln(2) with 32 significant bits (fdlibm ln2_hi).
     * {@code k * LN2_HI} is exact for {@code |k| < 2^21}. */
    private static final double LN2_HI = 0x1.62e42feep-1;
    /** Low part of ln(2) (fdlibm ln2_lo). {@code LN2_HI + LN2_LO} is ln(2) to ~2^-86. */
    private static final double LN2_LO = 0x1.a39ef35793c76p-33;

    /**
     * Precomputed factors for {@code k}-th element of the tail function {@code T}
     * in double-double (DD) precision.
     * Uses Bernoulli number {@code B_2k} divided by {@code 2k!}.
     * Provides M=51 terms. The rising factorial overflows after k=51 for s=1065.
     * The double-double zeta implementation uses at most M=40 terms; the double-double
     * joint pass for negative a uses up to all terms.
     */
    private static final DD[] FDD = {
        DD.ofSum(0.08333333333333333, 4.625929269271485E-18), // (1 / 6) / 2!
        DD.ofSum(-0.001388888888888889, 5.300543954373577E-20), // (-1 / 30) / 4!
        DD.ofSum(3.306878306878307E-5, -2.2300719288557665E-21), // (1 / 42) / 6!
        DD.ofSum(-8.267195767195768E-7, 3.457597454003665E-23), // (-1 / 30) / 8!
        DD.ofSum(2.08767569878681E-8, -1.2073450591132599E-24), // (5 / 66) / 10!
        DD.ofSum(-5.284190138687493E-10, 3.517096671929869E-27), // (-691 / 2730) / 12!
        DD.ofSum(1.3382536530684679E-11, -2.828354019907999E-29), // (7 / 6) / 14!
        DD.ofSum(-3.3896802963225827E-13, -1.4986928409964295E-29), // (-3617 / 510) / 16!
        DD.ofSum(8.586062056277845E-15, -6.05252374381974E-31), // (43867 / 798) / 18!
        DD.ofSum(-2.174868698558062E-16, 4.961617782549996E-33), // (-174611 / 330) / 20!
        DD.ofSum(5.5090028283602295E-18, -1.49827152194499E-35), // (854513 / 138) / 22!
        DD.ofSum(-1.3954464685812522E-19, -1.0350590497256251E-35), // (-236364091 / 2730) / 24!
        DD.ofSum(3.534707039629467E-21, 1.894231142684204E-37), // (8553103 / 6) / 26!
        DD.ofSum(-8.953517427037546E-23, -5.728752743153026E-39), // (-23749461029 / 870) / 28!
        DD.ofSum(2.267952452337683E-24, 1.3043458462619563E-40), // (8615841276005 / 14322) / 30!
        DD.ofSum(-5.744790668872202E-26, 1.663242973708004E-43), // (-7709321041217 / 510) / 32!
        DD.ofSum(1.455172475614865E-27, -5.613265715443096E-44), // (2577687858367 / 6) / 34!
        DD.ofSum(-3.6859949406653103E-29, 1.0778256413554197E-45), // (-26315271553053477373 / 1919190) / 36!
        DD.ofSum(9.336734257095045E-31, -3.9347970210731877E-47), // (2929993913841559 / 6) / 38!
        DD.ofSum(-2.36502241570063E-32, 2.0347170931532494E-49), // (-261082718496449122051 / 13530) / 40!
        DD.ofSum(5.990671762482134E-34, 1.6265467158179092E-50), // (1520097643918070802691 / 1806) / 42!
        DD.ofSum(-1.5174548844682903E-35, 5.493014407946745E-52), // (-27833269579301024235023 / 690) / 44!
        DD.ofSum(3.843758125454189E-37, -3.685053096067968E-53), // (596451111593912163277961 / 282) / 46!
        DD.ofSum(-9.736353072646691E-39, 2.258059165188444E-55), // (-5609403368997817686249127547 / 46410) / 48!
        DD.ofSum(2.466247044200681E-40, -1.505641802268162E-56), // (495057205241079648212477525 / 66) / 50!
        DD.ofSum(-6.247076741820743E-42, -2.7106815859687654E-58), // (-801165718135489957347924991853 / 1590) / 52!
        DD.ofSum(1.5824030244644914E-43, 2.545428531496969E-60), // (29149963634884862421418123812691 / 798) / 54!
        DD.ofSum(-4.008273685948936E-45, -2.2124211668946826E-61), // (-2479392929313226753685415739663229 / 870) / 56!
        DD.ofSum(1.0153075855569557E-46, -9.404269751258486E-63), // (84483613348880041862046775994036021 / 354) / 58!
        DD.ofSum(-2.5718041582418717E-48, -6.537655454012542E-65), // (-1215233140483755572040304994079820246041491 / 56786730) / 60!
        DD.ofSum(6.514456035233815E-50, -2.763626172529861E-66), // (12300585434086858541953039857403386151 / 6) / 62!
        DD.ofSum(-1.6501309906896525E-51, 3.1794529475063687E-68), // (-106783830147866529886385444979142647942017 / 510) / 64!
        DD.ofSum(4.179830628539476E-53, 2.617556823159939E-69), // (1472600022126335654051619428551932342241899101 / 64722) / 66!
        DD.ofSum(-1.058763466770291E-54, 6.6915528436035195E-71), // (-78773130858718728141909149208474606244347001 / 30) / 68!
        DD.ofSum(2.6818791912607708E-56, -8.70695425146146E-73), // (1505381347333367003803076567377857208511438160235 / 4686) / 70!
        DD.ofSum(-6.793279351107421E-58, 2.795667911354165E-74), // (-5827954961669944110438277244641067365282488301844260429 / 140100870) / 72!
        DD.ofSum(1.7207577616681404E-59, 4.65433497191727E-76), // (34152417289221168014330073731472635186688307783087 / 6) / 74!
        DD.ofSum(-4.358730329348894E-61, 2.8840522874209336E-77), // (-24655088825935372707687196040585199904365267828865801 / 30) / 76!
        DD.ofSum(1.1040792903684666E-62, 6.624841731022409E-79), // (414846365575400828295179035549542073492199375372400483487 / 3318) / 78!
        DD.ofSum(-2.7966655133781345E-64, 2.628041826403209E-81), // (-4603784299479457646935574969019046849794257872751288919656867 / 230010) / 80!
        DD.ofSum(7.084036501679471E-66, -5.026235239023924E-82), // (1677014149185145836823154509786269900207736027570253414881613 / 498) / 82!
        DD.ofSum(-1.794407408289224E-67, 1.5372719769275798E-84), // (-2024576195935290360231131160111731009989917391198090877281083932477 / 3404310) / 84!
        DD.ofSum(4.545287063611096E-69, 9.87696151726261E-87), // (660714619417678653573847847426261496277830686653388931761996983 / 6) / 86!
        DD.ofSum(-1.1513346631982051E-70, -7.192856523313341E-87), // (-1311426488674017507995511424019311843345750275572028644296919890574047 / 61410) / 88!
        DD.ofSum(2.9163647710923614E-72, -3.8911087510195904E-89), // (1179057279021082799884123351249215083775254949669647116231545215727922535 / 272118) / 90!
        DD.ofSum(-7.387238263497337E-74, -6.923136687699924E-90), // (-1295585948207537527989427828538576749659341483719435143023316326829946247 / 1410) / 92!
        DD.ofSum(1.8712093117637953E-75, 1.5886680102062367E-92), // (1220813806579744469607301679413201203958508415202696621436215105284649447 / 6) / 94!
        DD.ofSum(-4.739828557761799E-77, -9.517121002177184E-94), // (-211600449597266513097597728109824233673043954389060234150638733420050668349987259 / 4501770) / 96!
        DD.ofSum(1.2006125993354507E-78, -1.109850335891779E-95), // (67908260672905495624051117546403605607342195728504487509073961249992947058239 / 6) / 98!
        DD.ofSum(-3.0411872415142924E-80, 5.125117133572647E-97), // (-94598037819122125295227433069493721872702841533066936133385696204311395415197247711 / 33330) / 100!
        DD.ofSum(7.703417274705106E-82, 3.948211996024456E-99), // (3204019410860907078243020782116241775491817197152717450679002501086861530836678158791 / 4326) / 102!
    };

    /**
     * Precomputed factors for {@code k}-th element of the tail function {@code T}.
     * Uses Bernoulli number {@code B_2k} divided by {@code 2k!}.
     * This is the high part of {@link #FDD}.
     */
    private static final double[] F;

    static {
        // Limit the table size to the maximum number of correction terms.
        // The term M+1 is used to check convergence.
        F = Arrays.stream(FDD).limit(M + 1).mapToDouble(DD::hi).toArray();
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

    // Implementation Notes
    //
    // This describes zeta(s, a) for a > 0. Negative a is described in zetaNegativeImp.
    //
    // The function is evaluated using the Euler-Maclaurin (EM) formula. For any N >= 0:
    //
    //   zeta(s, a) = S + I + x^-s / 2 + T + R    (x = a+N)
    //
    // S = sum of (a+k)^-s for k in [0, N-1]
    // I = x^(1-s) / (s-1): the integral of the remaining sum to infinity
    // T = sum_{k=1}^{M} c_k x^(1-s): correction terms (see below)
    // R = the remainder after M correction terms. For real s > 1 it is bounded by about
    //     the first omitted term, so R is not computed: T is stopped when a term is
    //     negligible.
    //
    // The code writes the last three parts as one factor times a bracket:
    //
    //   zeta(s, a) = S + x^(1-s) * [1/(s-1) + 1/(2x) + sum_k c_k]
    //   c_k = B_2k / (2k)! * (s)_(2k-1) * x^-2k
    //
    // Each correction term has 3 factors:
    // - a Bernoulli coefficient B_2k / (2k)!, precomputed for k <= M (table F)
    // - a rising factorial (s)_(2k-1) = s (s+1) ... (s+2k-2)
    // - a power x^-2k
    // These give a recursion c_k = F_k * g_k with g_1 = s / x^2 and
    //   g_k = g_{k-1} * (s+2k-3) * (s+2k-2) / x^2
    // The coefficients fall by a factor approaching (2pi)^2 (alternating sign), but the
    // rising factorial grows without limit. So the size ratio of successive terms is about
    //   |c_k / c_{k-1}| ~ (s+2k)^2 / (2 pi x)^2
    // The terms decrease until 2k ~ 2 pi x - s and then diverge (an asymptotic series).
    // Convergence within M terms needs roughly x > (s + 2M) / (2 pi). Increasing N
    // increases x and moves the point of divergence further away.
    //
    // Cases that need at most one power function:
    // - zero: a bound on zeta is below 2^-1075 (no power function).
    // - EM0: a > 2 and the corrections converge at x = a (N = 0). The bracket needs no
    //   power function, so it is tested first and a^(1-s) is computed only on success.
    //   As a -> inf (or s is tiny) c_1 is negligible and this is the asymptotic
    //   approximation a^(1-s) * (1/(s-1) + 1/(2a)).
    // - single term: s >= 350, or a < 1 with a very large a^-s. The rest of the series
    //   is below the precision of a^-s, so zeta = a^-s.
    //
    // Elsewhere the method needs N > 0. A fixed N must be large enough for the tail to
    // converge over the entire domain, which costs N power functions everywhere. This
    // implementation chooses N dynamically. Terms (a+k)^-s are added to S for
    // k = 0, 1, ... and at each x = a + k the bracket is tested: it is used if a
    // correction term falls below 2^-56 of the estimated result S + x^(1-s)/(s-1)
    // within M terms, before the terms begin to increase. The estimate needs no extra
    // power function: x^(1-s) ~ x * x^-s. The test is cheap compared with a power
    // function and stops at the first terms that diverge. If the terms (a+k)^-s fall
    // fast enough (s >> a) the sum stops without the tail, when a bound on the remaining
    // series is negligible. At N = MAX_N the bracket is used without a convergence test;
    // with M = 16 the domain requires at most N = 7.
    //
    // At the exit x^(1-s) is estimated as x * x^-s (no power function) unless the
    // I term dominates the result (s near 1), where a direct power function is more
    // accurate. JMH benchmarks against a fixed N implementation show fewer power
    // function calls and a lower runtime across the domain.
    //
    // Accuracy depends mainly on the power function. S and the bracket are computed
    // in double-double precision and the result is rounded once, so the remaining
    // error is that of a power function, scaled by the ratio of the mantissas of the
    // result and the power (up to 2), plus the final rounding.
    //
    // When a + k is not exact in double precision, rounding it introduces a relative
    // error of up to ~s * 2^-53 in (a+k)^-s, which can be hundreds of ulp. The power is
    // corrected using the round-off of (a+k) (extPowxpn) at a small cost relative to
    // the power function.
    //
    // A sub-normal power has reduced precision: one bit is lost for each power of 2
    // below 2^-1022. When a term falls below 2^-1022 the whole sum is switched to a
    // scaled mode where every term and the sum are multiplied by 2^1022, and the result
    // is scaled back once at the end. A scaled term uses a split power:
    //   b^y * 2^1022 = b^(y/2) * 2^1022 * b^(y/2)
    // This needs one power function call and has full 53-bit precision. The only
    // overhead is recomputing the first sub-normal term.

    /**
     * Compute the power function {@code (x+n)^z} in double precision.
     */
    @FunctionalInterface
    interface PowOperator {
        /**
         * Applies this operator to the given operands.
         *
         * @param x Argument x
         * @param n Argument n
         * @param z Exponent z
         * @return the operator result
         */
        double apply(double x, int n, double z);
    }

    /**
     * Compute the power function {@code x^n} in double-double precision.
     * Results are returned as scaled values to prevent under and overflow.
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

    /** No instances. */
    private HurwitzZeta() {}

    /**
     * Computes the value of \( \zeta(s, a) \) over the domain \( s \gt 1 \) and
     * \( a \gt 0 \); or integer \( s \gt 1 \) and \( a \lt 0 \) not an integer.
     *
     * <p>Negative \( a \) is supported when \( s \) is an integer due to the support
     * for powers of negative real numbers. Note that every double value
     * \( s \ge 2^{52} \) is an integer.
     *
     * <p>The sign of zero indicates the side of \( a = 0 \): positive zero is the limit of
     * the domain \( a \gt 0 \); negative zero represents a small negative value that
     * underflowed and follows the rules for negative \( a \).
     *
     * <p>Special cases:
     * <ul>
     * <li>If either argument is nan, then the result is nan.</li>
     * <li>If the argument \( s \lt 1 \), then the result is nan.</li>
     * <li>If the argument \( a \) is negative infinity, then the result is nan.</li>
     * </ul>
     *
     * <p>Positive \( a \) (including positive zero):
     * <ul>
     * <li>If the argument \( s \) is 1, then the result is positive infinity (the series
     * diverges). Note that the Riemann zeta function
     * {@link RiemannZeta#value(double) RiemannZeta.value(1)} is nan (the pole between the series
     * and the analytic continuation for \( s \lt 1 \)).</li>
     * <li>If the argument \( s \) is positive infinity and \( a \lt 1 \) then the result is positive infinity.</li>
     * <li>If the argument \( s \) is positive infinity and \( a = 1 \) then the result is 1.</li>
     * <li>If the argument \( s \) is positive infinity and \( a \gt 1 \) then the result is 0.</li>
     * <li>If the argument \( a \) is positive zero, then the result is positive infinity.</li>
     * </ul>
     *
     * <p>Negative \( a \) (including negative zero):
     * <ul>
     * <li>If the argument \( s \) is not an integer (including positive infinity), then the
     * result is nan.</li>
     * <li>If the argument \( a \) is negative zero and \( s \) is 1, then the result is nan.</li>
     * <li>If the argument \( a \) is negative zero and \( s \gt 1 \) is an odd integer, then the
     * result is negative infinity.</li>
     * <li>If the argument \( a \) is negative zero and \( s \) is an even integer, then the
     * result is positive infinity.</li>
     * <li>If the argument \( a \) is an integer and \( s \) is an odd integer (including 1),
     * then the result is nan.</li>
     * <li>If the argument \( a \) is an integer and \( s \) is an even integer, then the
     * result is positive infinity.</li>
     * <li>If the argument \( a \) is not an integer and \( s \) is 1, then the result is
     * positive infinity.</li>
     * </ul>
     *
     * <p>For integer \( s \) the integers \( a = 0, -1, -2, \ldots \) are poles. For even
     * \( s \) the function tends to positive infinity from either side. For odd \( s \) it
     * tends to positive infinity from above and negative infinity from below, and the value at
     * the pole is undefined. At \( a = \pm 0 \) the sign of zero selects the side: the result
     * for integer \( s \gt 1 \) is that of the leading term \( a^{-s} \) computed using
     * {@link Math#pow(double, double)}. When \( s = 1 \) the series diverges to positive
     * infinity; the result is nan when the leading term is negative infinity
     * (\( a = -0 \)) or undefined (a negative integer).
     *
     * <p>Note: This function is evaluated for \( s \gt 1 \) where the series is convergent.
     * The special case of the Riemann zeta function with \( a = 1 \) may be evaluated for
     * \( s \lt 1 \) using {@link RiemannZeta#value(double)}.
     *
     * <p>The special case \( s = 2 \) is the trigamma function \( \psi_1(a) \) and is
     * computed using {@link Trigamma#value(double)}. The special case \( a = 1 \) with
     * \( s \gt 1 \) is computed using {@link RiemannZeta#value(double)}.
     *
     * @param s Argument.
     * @param a Argument.
     * @see Math#pow(double, double)
     * @return \( \zeta(s, a) \)
     */
    public static double value(double s, double a) {
        // a = -infinity is undefined: the function has no limit as a -> -infinity
        // (it is periodic in a with poles at the integers)
        if (Double.isNaN(s) || Double.isNaN(a) || s < 1 || a == Double.NEGATIVE_INFINITY) {
            return Double.NaN;
        }
        // s >= 1
        // a > -infinity
        // Use the faster Trigamma function if applicable (accuracy is similar).
        // Creates a consistent output between zeta(2, a) and trigamma(a).
        // Domain validation is consistent between the functions.
        if (s == 2) {
            return Trigamma.value(a);
        }
        if (Double.doubleToRawLongBits(a) < 0) {
            // a <= -0.0: requires integer s.
            // pow(a + k, -s) is complex for negative a + k when s is non-integer.
            // This includes a complex infinity when a is a negative integer.
            // Infinity is not an integer: the parity of the terms is unknown.
            // Note: Math.floor(inf) == inf.
            if (s == Double.POSITIVE_INFINITY || Math.floor(s) != s) {
                return Double.NaN;
            }
            if (a == 0) {
                // a = -0.0. The term (-0)^-s is infinite; all other terms are finite.
                // The sign of zero selects the side of the pole: an odd-order pole
                // (odd s) tends to -infinity from below. Math.pow computes this.
                // s = 1: -infinity + the divergent series (+infinity) is undefined.
                return s == 1 ? Double.NaN : Math.pow(a, -s);
            }
            final double ca = Math.ceil(a);
            if (ca == a) {
                // Pole of order s. Even s tends to +infinity from either side.
                // Odd s tends to +/-infinity from above/below: undefined at the pole
                // (an integer a has no sign of zero to select the side).
                // This includes s = 1.
                return SpecialMath.isOdd(s) ? Double.NaN : Double.POSITIVE_INFINITY;
            }
            if (s == 1) {
                // Finite terms + the divergent series
                return Double.POSITIVE_INFINITY;
            }
            return zetaNegativeImp(s, a, ca);
        }
        // a >= +0.0
        if (s == Double.POSITIVE_INFINITY) {
            // Limit as s -> infinity: terms (a+k)^-s with a+k < 1 are infinite;
            // with a+k > 1 are zero.
            if (a == 1) {
                // Riemman zeta
                return 1;
            }
            return a < 1 ? Double.POSITIVE_INFINITY : 0;
        }
        if (s == 1 || a == 0) {
            // Divergent series; or the term (+0)^-s is infinite and all other terms are positive
            return Double.POSITIVE_INFINITY;
        }
        // a > 0; 1 < s < infinity
        // Use the faster Riemann zeta function if applicable (accuracy is similar).
        // Creates a consistent output between zeta(s, 1) and zeta(s).
        // Done after domain validation, e.g.
        // this function will return NaN for s < 1 even when a==1.
        if (a == 1) {
            return RiemannZeta.value(s);
        }
        return zetaImp(s, a);
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)} for positive {@code a}.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     * The domain of {@code a} is expected to be positive.
     *
     * @param s Argument {@code s > 1}
     * @param a Argument {@code a > 0}
     * @return zeta(s, a)
     */
    // package-private for testing using a == 1 (Riemann zeta function)
    static double zetaImp(double s, double a) {
        // Euler-Maclaurin summation with N=0 if the correction terms converge.
        // This includes the asymptotic behaviour as a -> inf, or tiny s:
        // zeta ~ a^(1-s) / (s-1) + a^-s / 2 = a^(1-s) * (1 / (s-1) + 1 / (2a))
        // https://dlmf.nist.gov/25.11#E43
        // Requires a > 2 so a^(1-s) is not close to 1 (Math.pow is accurate).
        // firstEmK is the first k at which the Euler-Maclaurin tail is tried in the
        // forward summation: k = 0 is skipped if already tested here.
        final int firstEmK = a > 2 ? 1 : 0;
        if (firstEmK == 1) {
            final double z = zetaEm0(s, a);
            if (!Double.isNaN(z)) {
                return z;
            }
        }

        // First term. safePow is only required here: after the single-term trap
        // (s < SINGLE_TERM_S) the exponent is small (|y| < 2^31) and calls to Math.pow
        // are accurate for a base close to 1.
        double t = safePow(a, -s);

        // The remaining terms cannot be added to a^-s when:
        // - a^-s is very large (can overflow if 0 <= a < 1), see LARGE_T0
        // - s is large, see SINGLE_TERM_S
        if (t >= LARGE_T0 || s >= SINGLE_TERM_S) {
            return t;
        }

        // Now any (a+k)^-s cannot overflow and the sum cannot overflow.
        // Here a < ~2^66 (zetaEm0 converges for larger a) so a + k is exact in DD.

        // Methods are used to increase precision
        // - Extended precision summation (low cost)
        // - Extended precision power function using round-off from (a+k) (selectively applied)
        // - Computation of sub-normal power terms in parts (low cost)
        // - Scaling for sub-normal terms (no cost)

        // Reciprocal used for the convergence bounds (not required to be exact).
        // s > 1 + a * 2^-53 so the division is safe.
        final double rs1 = 1 / (s - 1);

        // Check the extended precision power can be used.
        // If there is no round-off from (a+k) use standard precision.
        // Note: s < SINGLE_TERM_S so the extended precision power is limited to |z| < 350.
        final PowOperator pow = twoSumLow(a, MAX_N, a + MAX_N) == 0 ?
            HurwitzZeta::stdPowxpn :
            HurwitzZeta::extPowxpn;

        // Scaling: if active, all terms and the sum are scaled by 2^1022.
        boolean scaled = false;
        // Half power of a split power term: t = ht * 2^1022 * ht
        double ht = 0;
        if (t < SCALED_SUM_THRESHOLD) {
            ht = pow.apply(a, 0, -s * HALF);
            // t is not zero: for a <= 2, a^-s >= 2^-350 (s < SINGLE_TERM_S); for a > 2 a
            // result a^-s < 2^-2097 is detected by the zero test in zetaEm0.
            t = ht * UPSCALE_1022 * ht;
            scaled = true;
        }

        // Forward summation of S_k = sum_{i<k} (a+i)^-s. At each k with x = a + k:
        // zeta(s, a) = S_k + x^(1-s) * [1 / (s-1) + 1 / (2x) + sum_{j>=1} c_j]
        // The sum is a normalised double-double (s0, s1) with |s1| <= ulp(s0) / 2.
        // The terms are decreasing so each term can be added using a fast-two-sum.
        // Here a < ~100 (zetaEm0 converges for larger a when s < SINGLE_TERM_S):
        // t_k / t_(k-1) = ((a+k-1) / (a+k))^s < ~0.99 so the computed terms are
        // ordered (s0 >= t_(k-1) > t_k) and the fast-two-sum is exact.
        // This computes the same result as DD.add(double).
        double s0 = 0;
        double s1 = 0;
        for (int k = 0;; k++) {
            if (k != 0) {
                // t = (a+k)^-s
                if (scaled) {
                    ht = pow.apply(a, k, -s * HALF);
                    t = ht * UPSCALE_1022 * ht;
                } else {
                    t = pow.apply(a, k, -s);
                    if (t < SCALED_SUM_THRESHOLD) {
                        // First sub-normal term: activate scaling.
                        // The sum is below ~2^-920 (it has not converged with a sub-normal
                        // term for s > 19.3) so scaling by 2^1022 cannot overflow and is exact.
                        // The scaled sum is normalised.
                        s0 *= UPSCALE_1022;
                        s1 *= UPSCALE_1022;
                        ht = pow.apply(a, k, -s * HALF);
                        t = ht * UPSCALE_1022 * ht;
                        scaled = true;
                    }
                }
            }
            // Euler-Maclaurin tail at x = a + k (k = 0 already tested if a > 2)
            if (k >= firstEmK) {
                // x = a + k (rounded). The round-off is computed in the bracket if required.
                final double x = a + k;
                // Estimate of x^(1-s) (scaled if the sum is scaled) used for convergence
                // and to detect a sub-normal x^(1-s). It is not required to be exact.
                final double px = x * t;
                // The convergence threshold is relative to the total S_k + x^(1-s) / (s-1).
                // At the maximum N the tail is used without a convergence requirement.
                // Fail-safe: with M = 16 the tail converges by k = 7 (see MAX_N); the forced
                // tail is never used.
                final DD f = emBracket(s, a, k, x, CONVERGED * (rs1 + s0 / px), k >= MAX_N);
                if (f != null) {
                    return emResult(pow, s, a, k, x, t, ht, px, s0, s1, f, scaled);
                }
            }
            // (s0, s1) += t
            final double q = s0 + t;
            final double e = fastTwoSumLow(s0, t, q) + s1;
            s0 = q + e;
            s1 = fastTwoSumLow(q, e, s0);
            // Convergence: the remainder of the series is bounded by the next term and an
            // integral:  sum_{j>k} (a+j)^-s <= t_{k+1} * (1 + (a+k+1) / (s-1))
            //                               <= t_k * (1 + (a+k+1) / (s-1))
            if (t * (1 + (a + k + 1) * rs1) < CONVERGED * s0) {
                return scaled ? s0 * Double.MIN_NORMAL : s0;
            }
        }
    }

    /**
     * Compute the result {@code S_k + x^(1-s) * f} at the Euler-Maclaurin exit
     * {@code x = a + k}, where {@code f} is the converged bracket
     * {@code [1 / (s-1) + 1 / (2x) + sum_j c_j]}.
     *
     * <p>If the sum is scaled, all terms and the sum are scaled by 2^1022.
     *
     * @param pow Power function.
     * @param s Argument s.
     * @param a Argument a.
     * @param k Number of terms in the sum S_k.
     * @param x Value of {@code a + k} (rounded).
     * @param t Term {@code x^-s} (scaled if the sum is scaled).
     * @param ht Half power {@code x^(-s/2)} of a split power term {@code t} (if scaled).
     * @param px Estimate {@code x * t}.
     * @param s0 High part of the sum S_k.
     * @param s1 Low part of the sum S_k.
     * @param f Euler-Maclaurin bracket.
     * @param scaled Set to true if the sum is scaled.
     * @return zeta(s, a)
     */
    private static double emResult(PowOperator pow, double s, double a, int k, double x,
                                   double t, double ht, double px, double s0, double s1,
                                   DD f, boolean scaled) {
        // x^(1-s) (scaled if the sum is scaled)
        final DD p;
        if (scaled) {
            // px < SCALED_SUM_THRESHOLD * UPSCALE_1022
            if (px < 1) {
                // Sub-normal x^(1-s). A power function would require a split
                // power. Use x * x^-s with an exact square of the half power:
                // x * (ht * 2^511)^2. This saves a power function and is
                // more accurate than the rounded split power t.
                final double h = ht * UPSCALE_511;
                p = DD.ofSum(a, k).multiply(DD.ofSquare(h));
            } else {
                // Normal x^(1-s): a power function is more accurate than
                // any estimate using the split power t.
                p = DD.of(UPSCALE_1022 * pow.apply(a, k, 1 - s));
            }
        } else {
            final double tail = px * f.hi();
            final boolean sumDominates = tail * MIN_SUM_TAIL_RATIO < s0;
            // Near the pole when the tail dominates: x^(1-s) close to 1 (see polePow).
            // The logarithm is only computed if |w| can be below POLE_W.
            final DD pp = sumDominates || (s - 1) * logBound(x) > POLE_SKIP ?
                null : polePow(s, x, twoSumLow(a, k, x));
            if (pp != null) {
                p = pp;
            } else if (sumDominates ||
                Math.getExponent(px) > Math.getExponent(x) + Math.getExponent(t)) {
                // Use the estimate x^(1-s) = x * x^-s, exact apart from the
                // error of x^-s. This saves a power function. It is used:
                // - if the sum dominates the result; or
                // - if the mantissa product m(x) * m(x^-s) carries (>= 2):
                //   the ulp error of the estimate is then at most the ulp
                //   error of x^-s.
                p = DD.ofSum(a, k).multiply(t);
            } else {
                // Compute x^(1-s) with a power function. This is more accurate
                // than the estimate when x^(1-s) / (s-1) dominates (s near 1).
                p = DD.of(pow.apply(a, k, 1 - s));
            }
        }
        if (scaled) {
            // Scaled result is above 2^-53: the double-double product is exact.
            return DD.ofSum(s0, s1).add(p.multiply(f)).hi() * Double.MIN_NORMAL;
        }
        if (s0 + p.hi() * f.hi() < DD_PRODUCT_THRESHOLD) {
            // Avoid a sub-normal low part of the double-double product
            return DD.ofSum(s0 * UPSCALE_106, s1 * UPSCALE_106)
                .add(p.scalb(106).multiply(f)).hi() * DOWNSCALE_106;
        }
        return DD.ofSum(s0, s1).add(p.multiply(f)).hi();
    }

    /**
     * Compute the Hurwitz zeta function using the Euler-Maclaurin sum with N=0 (no
     * series terms).
     *
     * <pre>
     * zeta(s, a) = a^(1-s) * [1 / (s-1) + 1 / (2a) + sum_{k>=1} c_k]
     * c_k = B_2k / (2k)! * (s)_(2k-1) * a^-2k
     * </pre>
     *
     * <p>The bracket does not require a power function. It is evaluated first and the
     * single power {@code a^(1-s)} is computed only if the correction series converges
     * within {@link #M} terms. The remainder after a term is bounded by 2 times the first
     * omitted term. If the first correction term {@code c_1} is negligible this is the
     * asymptotic approximation for large {@code a}, or tiny {@code s}.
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
     * double-double operations on {@code a} cannot overflow. The terms are decreasing
     * (the series stops if a term increases) and bounded by {@code c_1}.
     *
     * @param s Argument {@code s > 1}
     * @param a Argument {@code a > 2}
     * @return zeta(s, a), or NaN if the correction series did not converge
     */
    private static double zetaEm0(double s, double a) {
        // Zero result. Integral bound: zeta <= a^-s + a^(1-s) / (s-1).
        // a^(1-s) <= 2^(-e * (s-1)) with e = exponent(a) (a >= 2^e, e >= 1)
        // 1 / a <= 2^-e; 1 / (s-1) <= 2^-g with g = exponent(s-1)
        // zeta <= 2^(-e * (s-1)) * 2^(1 - min(e, g))
        // The result is below 2^-1075 (rounds to 0) when e * (s-1) > 1076 - min(e, g).
        // A margin of 2 allows for rounding of the product.
        // This includes all s >= 2^53, and all s >= SINGLE_TERM_S when a > 2^53.
        final int e = Math.getExponent(a);
        if ((s - 1) * e > 1078 - Math.min(e, Math.getExponent(s - 1))) {
            return 0;
        }

        final double a2 = a * a;
        // 1 / (s-1) is a lower bound for the bracket: the corrections sum is positive
        final double stop = CONVERGED / (s - 1);
        // g = (s)_(2k-1) * a^-2k
        double g = s / a2;
        double previous = Double.POSITIVE_INFINITY;
        final double c1 = Math.abs(F[0] * g);
        // Correction terms k >= 2 in double precision
        double sum = 0;
        // 2k as a double: avoids an int to double conversion in the loop
        double tk = 2;
        int k = 1;
        for (;; k++) {
            final double c = Math.abs(F[k - 1] * g);
            if (c < stop) {
                break;
            }
            // Correction terms 1 to k are required.
            // Asymptotic series: once the terms increase they cannot converge.
            if (k > M || c >= previous) {
                return Double.NaN;
            }
            if (k >= 2) {
                sum += F[k - 1] * g;
            }
            previous = c;
            g *= (s + tk - 1) * (s + tk) / a2;
            tk += 2;
        }

        // s - 1 is exact (s < 2^53).
        final DD f;
        // c_1 is included in the bracket unless negligible. This avoids up to ~0.1 ulp
        // error from omitting a term just below the convergence threshold.
        // A negligible c_1 (a > ~2^33) uses no corrections: a may be very large and the
        // double-double operations on a could overflow.
        if (k == 1 && c1 < stop * NEGLIGIBLE_C1) {
            // No corrections: asymptotic approximation. a may be very large.
            f = DD.fromQuotient(1, s - 1).add(HALF / a);
        } else {
            // Bracket: 1/(s-1) + 1/(2a) + s / (12 a^2) in double-double, then the corrections.
            // Here c_1 >= 2^-50 * stop so a < ~2^66 and the double-double operations are safe.
            // Avoid double-double division: a and s - 1 are exact.
            final DD ra = DD.fromQuotient(1, a);
            f = DD.fromQuotient(1, s - 1)
                .add(ra.multiply(HALF))
                .add(ra.square().multiply(DD.fromQuotient(s, 12)))
                .add(sum);
        }
        // a > 2 so a^(1-s) is not close to 1 (except near the pole) and Math.pow is accurate.
        // Computed before the pole test so the power can overlap the bracket computation.
        final double p = Math.pow(a, 1 - s);
        // Near the pole a^(1-s) is close to 1 (see polePow).
        // The logarithm is only computed if |w| can be below POLE_W.
        // Here a > 2 so the bound on |log2(a)| is the exponent e.
        if ((s - 1) * e <= POLE_SKIP) {
            // Pass the parts of f: f passed to a method that is not inlined (a cold call site)
            // escapes and C2 would allocate it on every call of this method.
            final double z = em0Pole(s, a, f.hi(), f.lo());
            if (z == z) {
                return z;
            }
        }
        if (p < SCALED_SUM_THRESHOLD) {
            // Sub-normal power: limited relative precision. The product would round twice
            // (p, then the result) and can be incorrectly rounded close to a tie.
            // Recompute as a split power with full relative precision:
            // a^(1-s) * 2^1022 = a^((1-s)/2) * 2^1022 * a^((1-s)/2).
            // The scaled power is normal and the scaled result is above ~2^-53 (the bracket
            // is above 1 / (s-1) and s < 2^53) so the double-double product is exact.
            // The final scaling rounds once.
            return f.multiply(scaledPow(HurwitzZeta::stdPowxpn, a, 0, 1 - s)).hi() * Double.MIN_NORMAL;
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
     * Compute the bracket of the Euler-Maclaurin tail at {@code x = a + k}.
     *
     * <pre>
     * 1 / (s-1) + 1 / (2x) + sum_{j>=1} c_j
     * c_j = B_2j / (2j)! * (s)_(2j-1) * x^-2j
     * </pre>
     *
     * <p>The series must converge within {@link #M} terms: {@code |c_j| < stop}. The
     * threshold is {@code 2^-56 * (1/(s-1) + extra)}, where {@code extra} is the current
     * sum relative to {@code x^(1-s)}. The terms {@code 1/(s-1)}, {@code 1/(2x)} and
     * {@code c_1} are summed in double-double precision; the remaining terms in double
     * precision.
     *
     * @param s Argument {@code s > 1} with {@code s < 2^53}
     * @param a Argument {@code a}
     * @param k Argument {@code k}
     * @param x Argument {@code x = a + k} rounded to double; {@code x > 0} with
     * {@code x < ~2^66}
     * @param stop Convergence threshold for the correction terms.
     * @param force If true return the series truncated before the smallest term (or
     * at M terms) if it does not converge.
     * @return the bracket, or null if the series did not converge
     */
    private static DD emBracket(double s, double a, int k, double x, double stop, boolean force) {
        final double x2 = x * x;
        // g = (s)_(2j-1) * x^-2j
        double g = s / x2;
        final double c1 = Math.abs(F[0] * g);
        double previous = Double.POSITIVE_INFINITY;
        // Correction terms j >= 2 in double precision
        double sum = 0;
        // 2j as a double: avoids an int to double conversion in the loop
        double tj = 2;
        int j = 1;
        for (;; j++) {
            final double c = Math.abs(F[j - 1] * g);
            if (c < stop) {
                break;
            }
            // Asymptotic series: once the terms increase they cannot converge.
            if (j > M || c >= previous) {
                // Fail-safe: force is not used (see MAX_N)
                if (!force) {
                    return null;
                }
                // Truncate: terms 1 to j-1
                break;
            }
            if (j >= 2) {
                sum += F[j - 1] * g;
            }
            previous = c;
            g *= (s + tj - 1) * (s + tj) / x2;
            tj += 2;
        }
        // Avoid double-double division: s - 1 is exact
        // a + k = (x, xl) is exact
        final DD rx = reciprocal(x, twoSumLow(a, k, x));
        DD f = DD.fromQuotient(1, s - 1).add(rx.multiply(HALF));
        // c_1 is included unless negligible (or truncated: j == 1 and c_1 >= stop;
        // only possible with force)
        if (j > 1 || c1 < stop && c1 >= stop * NEGLIGIBLE_C1) {
            f = f.add(rx.square().multiply(DD.fromQuotient(s, 12))).add(sum);
        }
        return f;
    }

    /**
     * Compute {@code x^(1-s)} close to 1 as the double-double {@code 1 + expm1(w)} with
     * {@code w = (1-s) ln x}, if {@code |w| < POLE_W}.
     *
     * <p>Near the pole {@code s = 1} a power function, or the estimate {@code x * x^-s},
     * rounds {@code x^(1-s)} close to 1 and loses the information in
     * {@code x^(1-s) - 1 ~ (1-s) ln x}, which determines the O(1) part of the result
     * {@code x^(1-s) / (s-1)}. The rounding error is not random when {@code x} is
     * effectively constant (e.g. {@code a} just below 1 and {@code s - 1 < 2^-48}:
     * {@code x ~ k + 1}); this created a biased result. The cost (log and expm1) is lower
     * than a power function; where this replaces the estimate {@code x * x^-s} (no power
     * function) it is an extra cost.
     *
     * <p>This is a separate method to keep the common path of the callers small.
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
     * Compute the Euler-Maclaurin sum with N=0 near the pole: {@code a^(1-s) * f} with
     * {@code a^(1-s) = 1 + expm1(w)} in double-double precision (see
     * {@link #polePow(double, double, double)}).
     *
     * <p>This is a separate method to keep the common path of zetaEm0 small. The bracket
     * is passed as its parts so that the caller's double-double does not escape.
     *
     * @param s Argument {@code s}.
     * @param a Argument {@code a > 2}.
     * @param fh Euler-Maclaurin bracket (high part).
     * @param fl Euler-Maclaurin bracket (low part).
     * @return the result, or NaN if {@code |w| >= POLE_W}
     */
    private static double em0Pole(double s, double a, double fh, double fl) {
        final DD p = polePow(s, a, 0);
        // fh + fl is normalised: the sum recreates the bracket exactly
        return p == null ? Double.NaN : DD.ofSum(fh, fl).multiply(p).hi();
    }

    /**
     * Get a lower bound {@code m} on {@code |log2(x)|} for {@code x > 0}:
     * {@code x in [2^e, 2^(e+1))} gives {@code m = e} if {@code e >= 0}, else {@code -e-1}.
     * Used to skip a logarithm: {@code |ln x| >= m ln 2}.
     *
     * @param x Value (a sub-normal x gives m = 1022, still a lower bound).
     * @return the bound
     */
    private static int logBound(double x) {
        final int e = Math.getExponent(x);
        return e >= 0 ? e : -e - 1;
    }

    /**
     * Compute the reciprocal of {@code x = xh + xl} where {@code |xl| <= ulp(xh) / 2}.
     *
     * <p>Uses {@code 1 / (xh + xl) = (1 / xh) * (1 - xl / xh + ...)}: the quotient
     * {@code 1 / xh} in double-double precision with a first order correction for the
     * low part. The omitted terms are below {@code 2^-106} relative. This avoids a
     * double-double division.
     *
     * @param xh High part of the value
     * @param xl Low part of the value
     * @return 1 / x
     */
    private static DD reciprocal(double xh, double xl) {
        final DD r = DD.fromQuotient(1, xh);
        if (xl == 0) {
            return r;
        }
        return DD.ofSum(r.hi(), r.lo() - r.hi() * (xl / xh));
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
        final double p = pow.apply(a, k, z * HALF);
        return p * UPSCALE_1022 * p;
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
        return SpecialMath.toInt(e);
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)} when {@code a} is
     * negative.
     *
     * <p>With {@code u = a - floor(a)} in {@code (0, 1)}:
     *
     * <pre>
     * zeta(s, a) = C_s(u) - (-1)^s zeta(s, 1-a)
     * C_s(u) = sum_{n in Z} (u+n)^-s = zeta(s, u) + (-1)^s zeta(s, 1-u)
     * </pre>
     *
     * <p>For even s all terms of {@code C_s} are positive: there is no significant
     * cancellation. For odd s the terms of {@code C_s} cancel when {@code u} is close to 1/2
     * and the result cancels close to a root.
     *
     * <p>The function is evaluated in double precision with the two largest terms either side
     * of zero computed in double-double precision:
     *
     * <ul>
     * <li>Even s: {@link #zetaNegativeDoubleScaled}. There is no significant cancellation.
     * <li>Odd s: a joint pass over the pairs of terms either side of zero
     * ({@link #zetaNegativeJoint}); if an error bound shows the result is not accurate, the
     * same in double-double precision ({@link #zetaNegativeJointDD}).
     * <li>Odd s and a half-integer: total cancellation of {@code C_s}; the result is
     * {@code zeta(s, 1-a)}.
     * </ul>
     *
     * <p><strong>Warning</strong>: No parameter validation is performed.
     *
     * @param s Argument {@code s > 1} and integer
     * @param a Argument {@code a < 0} (not an integer)
     * @param ca Ceil(a)
     * @return zeta(s, a)
     */
    // package-private for testing using s == 2 (trigamma function)
    static double zetaNegativeImp(double s, double a, double ca) {
        final boolean odd = SpecialMath.isOdd(s);
        // x = a - ceil(a) in (-1, 0); u = 1 + x
        final double x = a - ca;
        // Intentional float comparison
        if (odd && x == -HALF) {
            // Total cancellation of C_s: zeta(s, 1-a). 1 - a is exact (half-integer a).
            return zetaImp(s, 1 - a);
        }
        // Overflow for any non half-integer a when s >= 1067.
        // The dominant term is for x or 1+x closest to zero.
        if (s >= LARGE_S) {
            return odd && x > -HALF ? Double.NEGATIVE_INFINITY : Double.POSITIVE_INFINITY;
        }
        final int is = (int) s;
        // Overflow: the two largest terms are p = u^-s and q = (-1)^s (1-u)^-s with
        // u = 1 + x (estimate only) and 1 - u = -x (exact). All other terms of the result have
        // a magnitude below 4. Let m = max(|p|, |q|). Even s: the result is above m.
        // Odd s (opposite signs): if min/max <= 1/2 the result magnitude is above m/2 - 4.
        // Return infinity if this is above 2^1025 (margin for the log estimate).
        final double lu = Math.log1p(x);
        final double lv = Math.log(-x);
        final double logM = -is * Math.min(lu, lv);
        if (logM > OVERFLOW_LOG) {
            if (!odd) {
                return Double.POSITIVE_INFINITY;
            }
            // log(min/max) = -s |lu - lv| <= -ln(2)
            if (is * Math.abs(lu - lv) >= LN2 && logM - LN2 > OVERFLOW_LOG) {
                // Sign of the dominant term: u^-s > 0 if u < 1 - u
                return lu < lv ? Double.POSITIVE_INFINITY : Double.NEGATIVE_INFINITY;
            }
        }
        if (odd) {
            // Z in double-double precision if computed by the double precision joint pass
            final DD[] z = {null};
            final int[] ez = {0};
            final double r = zetaNegativeJoint(is, a, x, NEGATIVE_BITS, z, ez);
            // NaN when the precision is not achieved
            if (!Double.isNaN(r)) {
                return r;
            }
            return zetaNegativeJointDD(is, a, JOINT_DD_K, z[0], ez[0]);
        }
        // Even s: all terms (a+k)^-s are positive. The only subtraction is
        // zeta(s, 1-x) - zeta(s, 1-a) for the negative terms after the leading pair, used
        // when 1 - a > 1 - x + MAX_DIRECT: zeta(s, 1-a) is then below 0.001 of zeta(s, 1-x)
        // (s >= 4) and the cancellation is negligible.
        return zetaNegativeDoubleScaled(is, a, x, ca, MAX_DIRECT);
    }

    /**
     * Compute the value of the Hurwitz zeta function {@code zeta(s, a)} when {@code a} is
     * negative and {@code s} is even using double precision with the largest term each side
     * of zero in double-double precision.
     *
     * <p>With {@code x = a - ceil(a)} in {@code (-1, 0)} the result is {@code r = D + R} with
     * the leading pair {@code D = (1+x)^-s + x^-s} and the rest {@code R}: the remaining
     * positive terms {@code zeta(s, 2+x)} and the remaining negative terms (a direct sum, or
     * {@code zeta(s, 1-x) - zeta(s, 1-a)}). All terms are positive.
     *
     * <p>The leading terms are computed as fractions and exponents ({@link DD#pow(int, long[])})
     * and combined at a common scale {@code 2^e}: there is no overflow. The rest is computed
     * in absolute units ({@code |R| < 8}). The error bound of the leading pair (lead, units
     * of {@code 2^e}) is {@code 16 s eps} of each term (the documented bound of
     * {@link DD#pow(int, long[])}, eps = {@code 2^-106}) and {@code 2 eps} of the larger term
     * for the addition.
     *
     * <p>{@code D} and {@code R} are added at the scale of {@code R}: if the scale of
     * {@code D} is above {@code 2^1000} then {@code R} is negligible.
     *
     * <p>The magnitude of the rest is bounded before any zeta evaluation using the distance
     * {@code d = min(1+x, -x)} to the nearest integer: each side is at most
     * {@code (1+d)^-s (1 + (1+d)/(s-1))} and the zeta difference has two such parts, so
     * {@code |R| <= Rb = 4 (1+d)^-s (1 + (1+d)/(s-1))}. Decisions:
     *
     * <ol>
     * <li>Overflow: {@code |D| - Rb - lead >= 2^1024}: positive infinity.
     * <li>Negligible rest: {@code Rb + lead <= 2^-60 (|D| - Rb - lead)}: return {@code D}
     * (no zeta evaluations).
     * <li>Otherwise compute the rest and return {@code D + R}.
     * </ol>
     *
     * <p>The rest is at most about 0.19 of the result (s = 2, {@code u = 1/2}) and the error
     * of the parts computed in double precision is small relative to the result. The only
     * subtraction is {@code zeta(s, 1-x) - zeta(s, 1-a)}, used when
     * {@code 1 - a > 1 - x + maxDirect}: for {@code maxDirect = 16} (production)
     * {@code zeta(s, 1-a)} is then below 0.001 of {@code zeta(s, 1-x)} ({@code s >= 4}) and the
     * cancellation is negligible.
     *
     * @param s Argument s (even integer).
     * @param a Argument a.
     * @param x Fractional part {@code a - ceil(a)} in (-1, 0).
     * @param ca Ceiling of a.
     * @param maxDirect Maximum number of negative terms to sum directly.
     * @return zeta(s, a)
     */
    private static double zetaNegativeDoubleScaled(int s, double a, double x, double ca,
                                                   int maxDirect) {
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
        final double ad = Math.abs(d.hi());
        // Lower bound on |r| / 2^e
        final double lo = ad - rb - lead;
        // 1. Overflow: the result rounds to infinity if |r| >= 2^1024 (1 - 2^-54).
        // Margin 2^-50 for the rounding of lo. Note lo > 0: |D| >= 2^(s+1) is the minimum
        // at u = 1/2; the rest bound is at most 4.44 (s = 2, u = 1/2) where |D| = 8.
        if (Math.scalb(lo * (1 - 0x1.0p-50), e) == Double.POSITIVE_INFINITY) {
            return Double.POSITIVE_INFINITY;
        }
        // 2. Negligible rest
        if (rb + lead <= NEG_REST_NEGLIGIBLE * lo) {
            return Math.scalb(d.hi(), e);
        }
        // 3. Compute the rest R in absolute units (|R| < 8: no overflow; parts may be
        // sub-normal or zero).
        // Remaining positive side: zeta(s, 2+x). 2 + x is exact unless a in (-1, 0)
        // has bits below 2^-52. First order correction for the round-off e2:
        // zeta(s, b + e2) = zeta(s, b) - s e2 zeta(s+1, b) + O(e2^2).
        final double b = 2 + x;
        final double z2 = zetaImp(s, b);
        DD rest = DD.of(z2);
        final double e2 = DD.ofSum(2, x).lo();
        if (e2 != 0) {
            final double c = -s * e2 * zetaImp(s + 1, b);
            rest = rest.add(c);
        }
        // Remaining negative side: (a+k)^-s for k in [0, -ca), i.e. excluding x.
        if (-ca <= maxDirect) {
            for (double t = a; t < x; t += 1) {
                final double q = Math.pow(t, -s);
                rest = rest.add(q);
            }
        } else {
            // zeta(s, 1-x) - zeta(s, 1-a) (even s). 1 - x is exact for |a| >= 1.
            final double za = zetaImp(s, 1 - x);
            final double zb = -zetaImp(s, 1 - a);
            rest = rest.add(za).add(zb);
        }
        // Combine D 2^e and R. Here e <= SCALED_D_MAX so D 2^e cannot overflow:
        // if e > SCALED_D_MAX then |R| / 2^e < 2^-997 and the negligible rest exit is used.
        return d.scalb(e).add(rest).hi();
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
     * {@code JOINT_TRUNCATE_M}, only the pairs {@code k < m} are summed (no tail) and
     * {@code Z = zeta(s, u+m)} (the positive terms without a partner). The double-double
     * fallback uses the same rule, so it can reuse a recomputed {@code Z}.
     * </ul>
     *
     * <p>The overflow and negligible rest exits follow {@link #zetaNegativeDoubleScaled}.
     * Otherwise the result is accepted if a bound on its error is at most {@code 2^-bits} of
     * the result. The bound sums the error of the leading pair ({@code 16 s eps} of each
     * power, the documented bound of {@link DD#pow(int, long[])}, eps = {@code 2^-106}), of
     * each part computed in double precision, and of {@code Z}. The remaining cancellation is
     * between {@code C} and {@code Z} (near a root).
     *
     * @param s Argument s (odd integer).
     * @param a Argument a.
     * @param x Fractional part {@code a - ceil(a)} in (-1, 0); not -0.5.
     * @param bits Required precision of the result (before the final rounding).
     * @param zOut Z in double-double precision if recomputed (fraction; unchanged otherwise).
     * @param ezOut Exponent of Z.
     * @return zeta(s, a), or NaN if the precision is not achieved
     */
    private static double zetaNegativeJoint(int s, double a, double x, double bits, DD[] zOut, int[] ezOut) {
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
            return d.hi() > 0 ? Double.POSITIVE_INFINITY : Double.NEGATIVE_INFINITY;
        }
        if (rb + lead <= NEG_REST_NEGLIGIBLE * lo) {
            return Math.scalb(d.hi(), e);
        }
        // The leading pair alone always achieves the precision: in the series form the error
        // is (16 s + 16) eps of |g(0)|; in the two power form the ratio of the powers is above
        // e^0.5 and the error is below (16 s + 2) eps of the larger power, below 82 s eps of
        // |g(0)|. Both are below 2^-89 of |g(0)| for s < 1067.
        // The scale e is at most SCALED_D_MAX: |g(0)| >= ~2^(e-52) (u - v >= 2^-53) and the
        // rest bound is below 12; if e > SCALED_D_MAX the negligible rest exit is used.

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
        final boolean truncated = nm <= JOINT_TRUNCATE_M;
        final int kMax = truncated ? (int) nm - 1 : Integer.MAX_VALUE;
        // The loop ends: the remainder bound decreases to zero as k increases. The tail
        // usually converges first (at most 6 pairs on the domain test data).
        for (int k = 1;; k++) {
            if (k > kMax) {
                break;
            }
            // Remainder bound on sum_{j>=k} |g(j)| with m = min(u, v) + k. Mean value theorem:
            // |g(j)| = s |u - v| xi^(-s-1), xi >= m + j - k, so the sum <= |u - v| m^-s (s/m + 1).
            // Also each side: sum <= 2 m^-s (1 + m/(s-1)).
            final double m = dist + k;
            final double logRem = -s * Math.log(m) + Math.min(logW + Math.log1p(s / m),
                                                         LN2 + Math.log1p(m / (s - 1)));
            if (logRem < logC + JOINT_LOG_NEGLIGIBLE) {
                err += Math.exp(logRem);
                break;
            }
            // Pair at k: y = v + k, t = u + k (rounded; the powers use the exact sums)
            final double y = v + k;
            final double t = (k + 1) + x;
            final double yp = extPowxpn(v, k, -s);
            final double sl = s * Math.log1p(wh / y);
            final double l = sl / s;
            final boolean useExpm1 = Math.abs(sl) <= JOINT_Z;
            final double tp = useExpm1 ? 0 : extPowxpn(x, k + 1, -s);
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
            for (int j = 1;; j++) {
                final int p = s + 2 * j - 1;
                final double c = F[j - 1] * q * jointDiff(p, l, ypj, tpj, useExpm1);
                final double ac = Math.abs(c);
                if (ac <= thr) {
                    stop = ac;
                    break;
                }
                // Fail-safe: the terms diverge before JOINT_M terms are used
                if (ac >= prev || j > JOINT_M) {
                    // This path is reachable by ac >= prev. Coverage checks cannot observe it: javac
                    // jumps from the first condition directly to the loop exit; the break instruction
                    // is only executed by the second condition.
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
                break;
            }
            rest = rest.add(g);
            err += Math.abs(g) * 0x1.0p-49;
        }
        // Z = zeta(s, 1-a), or zeta(s, u+m) with u+m = (1+m)+x; the argument may be rounded
        final DD za = truncated ? DD.ofSum(1 + nm, x) : DD.ofDifference(1, a);
        final double z = zetaImp(s, za.hi());
        double errZ = z * 0x1.0p-51;
        if (za.lo() != 0) {
            errZ += s * 0x1.0p-53 * z;
        }
        // Parts: the pairs plus Z
        err += (parts + 1) * 0x1.0p-1073;
        // Combine (e <= SCALED_D_MAX: the scaled pair cannot overflow)
        final double leadE = Math.scalb(lead, e);
        // Sum without Z (exact scaling of the pairs, error terms are bounds)
        final DD c = d.scalb(e).add(rest);
        final double r = c.add(z).hi();
        if (err + leadE + errZ <= eps * Math.abs(r)) {
            return r;
        }
        // Z in double-double precision if the error without Z is within the budget.
        // |r| is not known before Z is recomputed: use the estimate less the error of Z.
        final double errC = err + leadE;
        if (errC <= eps * (Math.abs(r) + errZ)) {
            final int[] ez = {0};
            final DD zd = zetaDD(s, za, ez);
            zOut[0] = zd;
            ezOut[0] = ez[0];
            // The DD zeta error is ~2 eps (margin 2^-100 relative)
            final DD zk = zd.scalb(ez[0]);
            final double r2 = c.add(zk).hi();
            if (errC + Math.abs(zk.hi()) * 0x1.0p-100 + 0x1.0p-1073 <= eps * Math.abs(r2)) {
                return r2;
            }
        }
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
     * power and the series in {@code 1 / (2k+1)}.
     *
     * <p>This method is used when the double precision joint pass cannot achieve the
     * precision: close to a root, where {@code u} is close to 1/2 and {@code |s L(k)|} is
     * small (below 0.05; roots that require this method have {@code s <= 21}). The series
     * forms of {@code L} and {@code expm1} (and the recursion for {@code E(p)}) do not lose
     * precision to cancellation for any {@code |s L|}; their cost increases with
     * {@code |s L|} and they are not intended for arguments far from a half-integer.
     *
     * <p>The pairs {@code k < K} are summed; then the Euler-Maclaurin tail of {@code g} at
     * {@code K}: {@code I + g(K)/2 + sum_j F_j (s)_(2j-1) D(s+2j-1)} with
     * {@code D(p) = (v+K)^-p E(p)}, {@code E(p) = expm1(-p L(K))} and {@code I = D(s-1)/(s-1)}.
     * {@code E(p+2) = E(p) + E(2) + E(p) E(2)} (no cancellation).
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
     * @param z Z = zeta(s, 1-a), or zeta(s, u+m) for the truncated form, as a double-double
     * fraction (computed if null).
     * @param ez Exponent of Z.
     * @return zeta(s, a)
     */
    private static double zetaNegativeJointDD(int s, double a, int kTail, DD z, int ez) {
        final double x = a - Math.ceil(a);
        final double v = -x;
        final DD d = DD.ofSum(1, 2 * x);
        final long[] exp = {0};
        // Scale 2^-e0 for all terms: v^-s. Here u^-s / v^-s = exp(-s L(0)) is close to 1.
        final DD fv0 = DD.of(v).pow(-s, exp);
        final long ev0 = exp[0];
        final long e0 = ev0;
        // Shared atanh coefficients D_j = d^(2j+1) / (2j+1) (lazy)
        final List<DD> dj = new ArrayList<>();
        dj.add(d);
        final DD d2 = d.square();

        DD c = DD.ZERO;
        // Truncated form: pairs k < m, then Z = zeta(s, u+m)
        final double nm = 1 - Math.ceil(a);
        final boolean truncated = nm <= JOINT_TRUNCATE_M;
        final int kMax = truncated ? (int) nm - 1 : Integer.MAX_VALUE;
        // There is no exit when a bound on the remaining pairs is negligible (large s): the
        // Euler-Maclaurin tail at K is then also negligible and the result is equally accurate.
        for (int k = 0;; k++) {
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
            // L(k) by the shared series; E(-L) shared by the pair and the tail
            final DD l = jointLog(dj, d2, k);
            final DD e1 = expm1Neg(l);
            final DD g = yp.multiply(expm1Mul(e1, s));
            if (truncated) {
                c = c.add(g);
                if (k == kMax) {
                    break;
                }
                continue;
            }
            if (k < kTail) {
                c = c.add(g);
                continue;
            }
            // Euler-Maclaurin tail at K = k
            final double thr = Math.abs(c.add(g).hi()) * JOINT_DD_EPS;
            final DD iy = DD.ONE.divide(y);
            final DD iy2 = iy.square();
            // I = D(s-1) / (s-1)
            final DD dsm1 = yp.multiply(y).multiply(expm1Mul(e1, s - 1));
            DD tail = dsm1.divide(s - 1).add(g.multiply(0.5));
            // Terms j >= 1: p = s + 2j - 1
            final DD e2 = expm1Mul(e1, 2);
            DD ep = expm1Mul(e1, s - 1);
            DD ypj = yp.multiply(iy);
            DD q = DD.of(s);
            double prev = Double.POSITIVE_INFINITY;
            // Fail-safe: the terms converge before the end of the table and before they
            // diverge (asymptotic series): the test at >= prev is not used
            for (int j = 1; j < FDD.length; j++) {
                final int p = s + 2 * j - 1;
                // E(p) = E(p-2) + E(2) + E(p-2) E(2)
                ep = ep.add(e2).add(ep.multiply(e2));
                final DD dp = ypj.multiply(ep);
                final DD term = dp.multiply(q).multiply(FDD[j - 1]);
                final double at = Math.abs(term.hi());
                if (at <= thr || at >= prev) {
                    // This path is reachable by at <= thr. Coverage checks cannot observe it: javac
                    // jumps from the first condition directly to the loop exit; the break instruction
                    // is only executed by the second condition.
                    break;
                }
                prev = at;
                tail = tail.add(term);
                ypj = ypj.multiply(iy2);
                q = q.multiply((double) p * (p + 1));
            }
            c = c.add(tail);
            break;
        }
        // Z = zeta(s, 1-a), or zeta(s, u+m) with u+m = (1+m)+x (exact as a double-double)
        final DD zd;
        final int ezd;
        if (z == null) {
            final int[] e = {0};
            final DD za = truncated ? DD.ofSum(1 + nm, x) : DD.ofDifference(1, a);
            zd = zetaDD(s, za, e);
            ezd = e[0];
        } else {
            zd = z;
            ezd = ez;
        }
        // Combine. Here e0 <= SCALED_D_MAX so the scaled C cannot overflow: a larger scale
        // uses the negligible rest exit of the double precision joint pass.
        return c.scalb((int) e0).add(zd.scalb(ezd)).hi();
    }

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
        // Fail-safe loop limit: |z| <= 2^-12 converges by n ~ 9 (z^n / n! < 2^-110)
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
     * Compute {@code L(k) = 2 atanh(d / (2k+1))} using the shared coefficients
     * {@code D_j = d^(2j+1) / (2j+1)}, extended as required.
     *
     * @param dj Coefficients D_j (extended in place).
     * @param d2 d^2.
     * @param k Index k.
     * @return L(k)
     */
    private static DD jointLog(List<DD> dj, DD d2, int k) {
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
     * Helper function to add the fractional representation of two DD numbers.
     *
     * <p>Note a DD has a floating mantissa of 106+ bits. This method adds terms
     * whose exponents differ by up to 109 bits; a smaller term is ignored. This
     * matches the 2^-109 tolerance of the double-double context. The first ignored
     * difference (110 bits) would change the result with probability ~0.125.
     *
     * @param a Addend a.
     * @param ae Exponent of a.
     * @param b Addend b.
     * @param be Exponent of b.
     * @param e Exponent of the result.
     * @return the fraction part of the result
     */
    // package-private for testing
    static DD add(DD a, int ae, DD b, int be, int[] e) {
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
        final DD r = b.add(a.scalb((int) diff)).frexp(e);
        e[0] = addExponent(e[0], be);
        return r;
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
     * <p>The terms of the series use the extended precision power function
     * ({@link DDMath#pow(DD, int, long[])}) until the remaining terms are too small for the
     * error of the standard power function ({@link DD#pow(int, long[])}) to change the result.
     *
     * @param s Argument {@code s > 1}, expected {@code s < 1024}
     * @param a Argument {@code a >= 1}
     * @param exp base-2 exponent of the result.
     * @return zeta(s, a) fractional part in [0.5, 1)
     * @see DD#frexp(int[])
     */
    private static DD zetaDD(int s, DD a, int[] exp) {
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

        // Power function for the series (allows switching to a faster method)
        ScaledPowOperator powS = DDMath::pow;
        // Switch the series power to DD.pow when its error cannot change the result.
        // DD.pow(x, n) relative error is ~2|n| eps (eps = 2^-106; measured max < 2|n|
        // for |n| > 3, 3.5 (|n| - 1) for |n| = 2, 3). All remaining terms sum to R_k, so the
        // added error is < 2s eps R_k. Require this below the context epsilon relative to
        // the kept sum S_k, with a factor 2 margin: R_k <= S_k * epsilon / (4 s eps).
        boolean powSwitch = true;
        final double logSwitch = Math.log(DD_CONVERGED * 0x1.0p106 / (4.0 * s));

        // First term
        final DD t0 = DDMath.pow(a, -s, e);
        final int et0 = intExponent(e[0]);

        // Large a: no asymptotic trap is required. At k=0 the Euler-Maclaurin tail at x = a
        // converges at its first term when s(s-1)/(12 a^2) is below epsilon (a > ~s 2^53
        // for epsilon 2^-109); the result is then I + t0/2 (DLMF 25.11.43) with no forward
        // terms. Below this the required correction terms are added at k=0.

        // No single term exit: a >= 1 so t0 <= 1 and the remaining terms are not negligible.
        // Any (a+n)^-s cannot overflow and the sum cannot overflow.
        // However the terms may be sub-normal and we can add them using a fractional
        // representation with a separate base 2 exponent.

        // Dynamic N: the terms (a+k)^-s are computed in ascending k and kept. At each
        // x = a + k the Euler-Maclaurin tail at x is tested (converged, diverged or M terms).
        // On exit the kept terms are summed in ascending order of magnitude: a
        // double-double sum is only accurate to ~106 bits when the terms ascend.
        // The convergence tests use a natural log estimate of the forward sum.
        // There is no exit using only the forward sum when a bound on the remaining terms
        // is negligible (large s): the Euler-Maclaurin tail at x is then also negligible
        // and the tail exit is equally accurate.
        final double logEps = Math.log(DD_CONVERGED);
        final DD[] terms = new DD[DD_MAX_N + 1];
        final int[] eterms = new int[DD_MAX_N + 1];
        terms[0] = t0;
        eterms[0] = et0;
        double logEst = Double.NEGATIVE_INFINITY;
        for (int k = 0;; k++) {
            if (powSwitch && k != 0) {
                // Bound on the remaining terms: sum_{j>=k} (a+j)^-s <= (a+k)^-s (1 + (a+k)/(s-1))
                final double xk = a.hi() + k;
                final double logRem = -s * Math.log(xk) + Math.log1p(xk / (s - 1));
                if (logRem <= logSwitch + logEst) {
                    powS = DD::pow;
                    powSwitch = false;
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
            final double logStop = logEps + logAddExp(logEst,
                logAddExp(logI, logPxf + eth * LN2));
            // Stop threshold as a fraction and power of 2: exp(logStop) = mStop * 2^cStop,
            // mStop in [0.5, 1]. The tail terms are compared using their exponent
            // (no log in the loop).
            final long cStop = (long) Math.ceil(logStop / LN2);
            final double mStop = Math.exp(logStop - cStop * LN2);

            // T: sum_j B_2j / (2j)! (s)_(2j-1) x^-(2j-1+s), alternating in sign.
            // Terms use a fractional representation (no overflow or underflow).
            // Fail-safe: the tail always converges before DD_MAX_N (see DD_MAX_N)
            final boolean force = k >= DD_MAX_N;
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
            for (j = 0; j < DD_M; j++) {
                if (j != 0) {
                    // p = x^-(2j-1+s)
                    if (x2 == null) {
                        // Divide by x^2 using multiplication
                        x2 = DDMath.pow(x, -2, e);
                        ex2 = e[0];
                    }
                    p = p.multiply(x2).frexp(exp);
                    ep += exp[0] + ex2;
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
                    tsum = add(tsum, etsum, t, intExponent(et), exp);
                    etsum = exp[0];
                }
            }
            // Exit with the Euler-Maclaurin tail at x = a + k
            if (converged || force) {
                // I may dominate the result: compute x^(1-s) with the power function for
                // the important terms (the estimate above uses the series power).
                DD ti = DDMath.pow(x, 1 - s, e);
                final long el = e[0];
                ti = ti.divide(s - 1).frexp(exp);
                final int eti = intExponent(el + exp[0]);
                // Sum in ascending order of magnitude: T, x^-s / 2, terms k-1 .. 1
                DD sum = px;
                int es = eth;
                // Fail-safe: the tail sum is null only if the first tail term is below the
                // threshold, which requires x > ~s 2^52 (here x < 2^53)
                if (tsum != null) {
                    sum = add(tsum, etsum, px, eth, exp);
                    es = exp[0];
                }
                for (int i = k - 1; i > 0; i--) {
                    sum = add(sum, es, terms[i], eterms[i], exp);
                    es = exp[0];
                }
                if (k == 0) {
                    return add(sum, es, ti, eti, exp);
                }
                // When a in [0, 1] t0 may be the dominant term. Add I and t0 in magnitude order.
                if (et0 > eti) {
                    sum = add(sum, es, ti, eti, exp);
                    return add(sum, exp[0], t0, et0, exp);
                }
                sum = add(sum, es, t0, et0, exp);
                return add(sum, exp[0], ti, eti, exp);
            }
            logEst = logAddExp(logEst, logPx);
        }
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
    private static double logAddExp(double p, double q) {
        // Zero term: log(0) = -inf. Avoids NaN from -inf - -inf.
        // (A single -inf argument is handled by the formula: exp(-inf) = 0.)
        if (p == Double.NEGATIVE_INFINITY) {
            return q;
        }
        final double max = Math.max(p, q);
        return max + Math.log1p(Math.exp(Math.min(p, q) - max));
    }

    /**
     * Standard precision {@code (x+n)^z}.
     *
     * @param x Argument x
     * @param n Argument n
     * @param z Exponent z
     * @return the result
     */
    private static double stdPowxpn(double x, int n, double z) {
        return Math.pow(x + n, z);
    }

    /**
     * Extended precision power function {@code (x+n)^z}.
     *
     * <p>This method is used to compute the power function terms of
     * the infinite series {@code (x+k)^-s}. It is limited to the expected arguments
     * of the zeta function use case:
     *
     * <ul>
     * <li>{@code x > 0}
     * <li>{@code n >= 0}
     * <li>{@code x+n} finite
     * <li>{@code -350 < z < 0}
     * </ul>
     *
     * <p>The exponent is {@code -s}, {@code 1-s}, or half of these for a scaled power.
     * It is limited by the single-term trap for large {@code s} ({@link #SINGLE_TERM_S}).
     *
     * <p>This method has no advantage over {@code Math.pow(x+n, z)} when there is no
     * round-off component to (x+n). In the event that {@code (x+n)} is exact this method
     * will return the same result as {@code Math.pow(x+n, z)}.
     *
     * <p>Calling with {@code n=0} will return {@code Math.pow(x, z)}. More generally
     * this method should not be called when {@code x + n} does not create a change of
     * exponent between {@code x} and {@code x + n}, and may offer no benefit even if the
     * exponent does change depending on the arguments. For example if {@code |x| < 2^52}
     * and is an integer then addition of any {@code int} value will be exact.
     *
     * @param x Argument x ({@code 0 < x < 2^53})
     * @param n Argument n ({@code >= 0})
     * @param z Exponent z ({@code -350 < z < 0})
     * @return the result
     */
    // package-private for testing
    static double extPowxpn(double x, int n, double z) {
        // (s+ss)^z = s^z * (1+t)^z with t = ss/s and |t| <= 2^-53.
        //
        // Taylor series:
        // (1 + t)^z = 1 + zt + z(z-1)t^2/2! + z(z-1)(z-2)t^3/3! + ...
        // for |t| < 1 and real z
        //
        // For |z| < 350 the second term is below (350 * 2^-53)^2 / 2 < 2^-90 relative
        // to the result and is ignored. The sign of ss is not changed: the
        // correction can be in either direction.

        // Compute the exact double-double sum.
        // Avoid generation of a DD intermediate by directly using twoSum.
        final double s = x + n;
        final double ss = twoSumLow(x, n, s);
        // safePow is not required: the Math.pow error close to x=1 (see safePow)
        // only occurs for |z| > 2^31. Here |z| < 350, e.g. (a+1)^-s for a -> 0.
        final double r = Math.pow(s, z);
        return r + r * (z * ss / s);
    }

    /**
     * Compute the round-off of the sum of two numbers {@code a} and {@code b} using
     * Knuth two-sum algorithm. The values are not required to be ordered by magnitude,
     * i.e. the result is commutative {@code s = a + b == b + a}.
     *
     * <p>Copied from {@code o.a.c.numbers.core.DD}.
     *
     * @param a First part of sum.
     * @param b Second part of sum.
     * @param x Sum.
     * @return the sum round-off
     */
    private static double twoSumLow(double a, double b, double x) {
        // (x, xx) = a + b
        // bVirtual = x - a
        // aVirtual = x - bVirtual
        // bRoundoff = b - bVirtual
        // aRoundoff = a - aVirtual
        // xx = aRoundoff + bRoundoff
        final double bVirtual = x - a;
        return (a - (x - bVirtual)) + (b - bVirtual);
    }

    /**
     * Compute the round-off of the sum of two numbers {@code a} and {@code b} using
     * Dekker's two-sum algorithm. The values are required to be ordered by magnitude:
     * {@code |a| >= |b|}.
     *
     * <p>If {@code a} is zero and {@code b} is non-zero the returned value is zero.
     *
     * <p>Copied from {@code o.a.c.numbers.core.DD}.
     *
     * @param a First part of sum.
     * @param b Second part of sum.
     * @param x Sum.
     * @return the sum round-off
     */
    private static double fastTwoSumLow(double a, double b, double x) {
        // (x, xx) = a + b
        // bVirtual = x - a
        // xx = b - bVirtual
        return b - (x - a);
    }

    /**
     * Safe single term power function {@code x^y}.
     *
     * <p>This method is used to compute the power function accurately when
     * {@code x -> 1} and {@code |y|} is large. It is limited to the expected arguments
     * of the zeta function use case:
     *
     * <ul>
     * <li>{@code x > 0} and finite
     * <li>{@code y < 0}
     * </ul>
     *
     * <p>This method has no advantage over {@code Math.pow(x, y)} when {@code x} is not
     * close to 1 or {@code |y| <= 2^31}. The method exists to address
     * <a href="https://bugs.openjdk.org/browse/JDK-8326547">JDK-8326547</a> where
     * {@link Math#pow(double, double)} can be outside the 1 ULP specification for
     * {@code |y| > 2^31} and {@code |1-x| < 2^-20}, with a lower limit of {@code ~1.65e-7}
     * for {@code x > 1} and {@code 2^-24} for {@code x < 1}. The deviation can be
     * over 700 ULP. The error is in the fdlibm pow algorithm used by
     * {@link StrictMath#pow(double, double)} on all platforms, and by
     * {@code Math.pow} on platforms with no pow intrinsic (e.g. AArch64), or on
     * x86_64 in Java 8 for sub-normal results. This bug has been fixed in JDK 27 but no
     * backport exists at the time of development (Nov 2026). This library supports
     * Java 8 and must return an accurate zeta result for the entire domain
     * {@code a > 0}.
     *
     * <p>Use of this helper function will be removed when backports exist on the minimum
     * target Java version.
     *
     * @param x Argument x
     * @param y Argument y
     * @return the result
     * @see <a href="https://bugs.openjdk.org/browse/JDK-8326547">JDK-8326547:
     * StrictMath.pow returns results outside of a 1 ulp error bound</a>
     */
    // package-private for testing
    static double safePow(double x, double y) {
        // Exact for x in [0.5, 2]: |eps| is either 0 or >= 2^-53.
        final double eps = x - 1;
        // Note: x == 1 (eps == 0) uses Math.pow which is exact:
        // 1 for any finite y; NaN for infinite y.
        // NaN y uses Math.pow.
        if (Math.abs(y) > SAFE_POW_Y && Math.abs(eps) < SAFE_DEVIATION_FROM_1 && eps != 0) {
            return pow1p(eps, y);
        }
        return Math.pow(x, y);
    }

    /**
     * Platform independent implementation of {@code (1+x)^y}.
     *
     * <p>This method is accurate as {@code x -> 0} for large {@code |y|}: the error
     * bound is ~1.5 ULP (assuming {@link Math#exp(double)} is accurate to 1 ULP); the
     * measured maximum error is ~1.25 ULP. It is limited to the expected arguments of the
     * zeta function use case:
     *
     * <ul>
     * <li>{@code x = a - 1} for a double {@code a}: {@code x} is exact and
     * {@code 2^-53 <= |x| < 2^-20}. Either sign of {@code x} is supported.
     * <li>{@code y} not NaN. Either sign of {@code y} is supported. Infinite {@code y}
     * returns the limit 0 or infinity.
     * </ul>
     *
     * <p><strong>Warning:</strong> This method does not expect to be called with
     * {@code x=0} where the result for {@code Math.pow(1, y)} is 1 for any finite
     * argument {@code y} and NaN otherwise. This argument is filtered in
     * {@link #safePow(double, double)}.
     *
     * <p>Method: computes {@code z = y * ln(1 + x)} as a double-double {@code (zh + zl)}
     * and returns {@code exp(zh) * (1 + zl)}. The exponent must be carried to ~70 bits
     * because the absolute error in {@code z} becomes the relative error in the result,
     * and {@code |z|} can be up to ~745 (underflow) or ~710 (overflow); a double
     * {@code z} loses log2(745) ~ 9.5 bits. Note: {@code exp(y * log1p(x))} has errors
     * of 100-1000 ULP.
     *
     * @param x Argument x
     * @param y Argument y
     * @return the result (1+x)^y
     */
    private static double pow1p(double x, double y) {
        // z = y * ln(1+x) = p + t with p = y * x.
        // |t| <= |p| * |x| / 2 + ulp(p) < 4e-4 here, so
        // p < -746 gives z < -745.9 (result < 2^-1075 = e^-745.13: rounds to 0) and
        // p > 710 gives z > 709.9 (result > MAX_VALUE = e^709.78: overflows).
        // Every |y| > 2^996 exits here as |x| >= 2^-53 makes |p| >= 2^943.
        final double p = y * x;
        if (p < -746) {
            return 0;
        }
        if (p > 710) {
            return Double.POSITIVE_INFINITY;
        }
        // Here |y| <= 746 / |x| <= 746 * 2^53 < 2^63 so the split of y in the
        // exact product cannot overflow.

        // ln(1+x) = x + lo, lo = -x^2/2 + x^3/3 - x^4/4 + x^5/5
        // Plain Horner evaluation is sufficient. lo only enters z as y*lo, with
        // |y*lo| <= |p|*|x|/2 <= 746 * 2^-21 ~ 3.6e-4, so a few ulp of rounding error
        // in lo is ~8e-20 absolute in z: < 0.001 ulp in the result.
        // Term contributions to z are p * x^(k-1) / k (|p| <= 746, |x| < 2^-20):
        //   x^4/4: up to ~1.6e-16 (~1.5 ulp) - required.
        //   x^5/5: up to ~1.2e-22 (~1e-6 ulp) - kept as a margin.
        //   x^6/6 (truncated): up to ~1e-28 absolute in z, < 2^-102 relative to ln(1+x).
        final double lo = x * x * (-0.5 + x * (1.0 / 3 - x * (0.25 - x * 0.2)));
        // Exact round-off of y*x. Exact unless |p| < ~2^-968 where any error
        // is below 2^-1000 absolute in z and irrelevant to exp(z).
        final double pe = DD.ofProduct(y, x).lo();
        final double t = pe + y * lo;
        double zh = p + t;
        // fast two-sum, |p| >= |t|
        double zl = t - (zh - p);
        if (zh < -746) {
            // result < 2^-1075: underflows to 0
            return 0;
        }
        if (zh > 710) {
            // result > MAX_VALUE: overflows
            return Double.POSITIVE_INFINITY;
        }
        // Scale into [-700, 700] so exp(zh) neither overflows nor is sub-normal;
        // the final scalb then rounds once.
        int k = 0;
        if (zh < -700) {
            k = (int) Math.ceil((-700 - zh) / LN2_HI);
        } else if (zh > 700) {
            k = -(int) Math.ceil((zh - 700) / LN2_HI);
        }
        if (k != 0) {
            // (zh + zl) + k * ln2, renormalised so |zl| <= ulp(zh)/2.
            // zh + k * LN2_HI is exact: k * LN2_HI (|k| <= 68) is a multiple of 2^-32
            // with at most 39 significant bits; zh (|zh| <= 746) is a multiple of 2^-43;
            // and the sum (|sum| <= 700) is representable on that grid.
            final double h = zh + k * LN2_HI;
            final double l = zl + k * LN2_LO;
            zh = h + l;
            zl = l - (zh - h);
        }
        double r = Math.exp(zh);
        // exp(zh + zl) ~ exp(zh) * (1 + zl), |zl| < ~2^-43
        r += r * zl;
        return k == 0 ? r : Math.scalb(r, -k);
    }
}
