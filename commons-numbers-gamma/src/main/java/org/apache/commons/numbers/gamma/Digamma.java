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
 * <a href="https://en.wikipedia.org/wiki/Digamma_function">Digamma function</a>.
 *
 * <p>It is defined as the logarithmic derivative of the \( \Gamma \)
 * ({@link Gamma}) function:
 *
 * <p>\[ \psi(x) = \frac{d}{dx}(\ln \Gamma(x)) = \frac{\Gamma^\prime(x)}{\Gamma(x)} \]
 *
 * <p>Arguments \( x \le -1 \) are handled using a reflection to make \( x \) positive:
 *
 * <p>\[ \psi(1-x) = \psi(x) + \frac{\pi}{\tan(\pi x)} \]
 *
 * <p>The reflection term is computed from the exact fractional part of \( x \), and
 * \( \psi(1-x) \) from the exact argument \( -x \) using \( \psi(1-x) = \psi(-x) - \frac{1}{x} \).
 *
 * <p>For large \( x \) the function uses the asymptotic expansion:
 *
 * <p>\[ \psi(x) = \ln(x) + \frac{1}{2x} - \sum_{n=1}^\infty \frac{B_{2n}}{2nx^{2n}} \]
 *
 * <p>where \( B_{2n} \) is a Bernoulli number. Note that the expansion is divergent after
 * a small number of terms, and the exact point of divergence depends on \( x \). The
 * expansion can be truncated at a term too small to affect the result. Here the limit
 * is chosen as \( x = 10 \) and the summation evaluated as a polynomial in \( 1 / x^2 \).
 *
 * <p>For \( x \lt 10 \) the argument is shifted to \( [1, 2] \)
 * and a rational approximation is used for the region that contains the root.
 * Arguments are shifted using the recurrence relation:
 *
 * <p>\[ \psi(x + 1) = \psi(x) + \frac{1}{x} \]
 *
 * <p>For \( x \in (0, 1) \) and \( x \in (2, 10) \) the shift terms and the value on
 * \( [1, 2] \) are summed in extended precision with a single final rounding. For
 * \( x \in (0, 1) \) the reciprocal \( 1/x \) is computed in extended precision. For
 * \( x \in (-1, 0) \) the two shift terms are combined to avoid their cancellation close to
 * \( x = -1/2 \):
 *
 * <p>\[ \psi(x) = \psi(x + 2) - \frac{1 + 2x}{x (1 + x)} \]
 *
 * <p>When the shifted argument \( x + 1 \) or \( x + 2 \) is inexact its round-off is
 * corrected using the derivative (the {@link Trigamma trigamma function}).
 *
 * <p>The non-positive integers \( x = 0, -1, -2, \ldots \) are poles. For negative
 * \( x \) the function increases from negative to positive infinity between each pair of
 * consecutive integers, so each interval contains one root.
 *
 * <p>Near each negative root the result is computed from terms that cancel, and the relative
 * error grows as the result approaches zero (it is unbounded at the root); the absolute error
 * remains small, a few ulp of the largest term. For example, errors of several hundred ulp
 * are observed where the terms are ~250 times the result. The reflection uses
 * {@link Math#tan(double)}; near the roots the result may differ between JVMs by more than
 * one ulp.
 *
 * <p>This code has been adapted from:
 * <ul>
 *  <li>The <a href="https://www.boost.org/">Boost</a>
 *      {@code c++} implementation {@code <boost/math/special_functions/digamma.hpp>}</li>
 * </ul>
 *
 * @see Gamma
 * @see
 * <a href="https://www.boost.org/doc/libs/1_92_0/libs/math/doc/html/math_toolkit/sf_gamma/digamma.html">
 * Boost C++ Digamma function</a>
 */
public final class Digamma {
    /** Private constructor. */
    private Digamma() {
        // intentionally empty.
    }

    /**
     * Computes the digamma function.
     *
     * <p>Special cases:
     * <ul>
     * <li>If the argument is infinity, then the result is infinity.</li>
     * <li>If the argument is zero or a negative integer, then the result is nan.</li>
     * <li>If the argument is negative infinity, then the result is nan.</li>
     * <li>If the argument is nan, then the result is nan.</li>
     * </ul>
     *
     * <p>Note: Integer arguments {@code x <= 0} are poles. As {@code x} approaches a pole
     * from below or above the value tends to infinity or -infinity. There is a discontinuity
     * at the pole and this function returns nan.
     *
     * @param x Argument.
     * @return digamma(x)
     */
    public static double value(double x) {
        return BoostDigamma.digamma(x);
    }
}
