#!/usr/bin/env python3
"""Finite checks for the numbered estimates in the accompanying paper. Python 3.8+, no external packages.

These tests check identities, finite examples, and selected asymptotic budgets.
They do not verify the PDE estimates, random-metric theorem, or limiting claims.
"""
import cmath
from fractions import Fraction as F
from itertools import product
from math import ceil, exp, factorial, log, pi, sin, sqrt
from random import Random

results = {}


def check(group, ok, detail):
    if not ok:
        raise AssertionError((group, detail))
    results[group] = results.get(group, 0) + 1


def close(a, b, tol=2e-10):
    return abs(a - b) <= tol * (1 + abs(a) + abs(b))


def geometric_transport():
    # Rational tanh values from x=exp(r). Hyperbolic Jacobi determinant.
    for d, x, y in product(range(2, 10), range(2, 8), range(8, 14)):
        x, y = F(x), F(y)
        sh = lambda z: (z - 1/z)/2
        ch = lambda z: (z + 1/z)/2
        w2 = (sh(x)/sh(y))**(d-1)
        check("14-17 Jacobi comparison", w2 <= (x/y)**(d-1), (d, x, y))
        c, s = ch(y), sh(y)
        # Along r=rho*t, d log W/dt cancels div Z/2.
        for rho in (F(4, 5), F(1), F(9, 8)):
            t = F(7, 3)
            phi_t = (1-rho**2)/2
            w_log_t = -1/(2*t) - rho*(d-1)*c/(2*s)
            div_z = 1/t + rho*(d-1)*c/s
            check("16-18 phase and transport", phi_t+(rho**2-1)/2 == 0
                  and 2*w_log_t+div_z == 0, (d, y, rho))
    # Direct 1D free evolution with a constant complex weight. The WKB
    # recursion for initial amplitude x^2 stops at its first correction.
    for t, x, h, q in product([1, 1.5, 4], [-2, -1, 0, 1], [0.5, 0.125, 0.01],
                              [0, -0.5, -1+0.5j]):
        amp = (x/t)**2 + 1j*h*(1-1/t)
        amp_t = -2*x*x/t**3 + 1j*h/t**2
        amp_x, amp_xx = 2*x/t**2, 2/t**2
        # Both sides are divided by t^(-1/2) exp(q(t-1)+i phi/h).
        dt = amp_t + (q-1/(2*t)+1j*(1-(x/t)**2)/(2*h))*amp
        dx2 = amp_xx + 2j*x*amp_x/(t*h) + (1j/(t*h)-(x/(t*h))**2)*amp
        check("18 differential recursion", close(dt, 0.5j*h*dx2+(q+0.5j/h)*amp),
              (t, x, h, q))


def polynomials():
    # Exact repeated adjoint integration by parts, equation (32).
    # Compare two representations at zero, series division vs common denominator.
    def deriv(p):
        return [i*p[i] for i in range(1, len(p))] or [F(0)]

    def mul(p, q):
        out = [F(0)]*(len(p)+len(q)-1)
        for i, a in enumerate(p):
            for k, b in enumerate(q):
                out[i+k] += a*b
        return out

    def sub(p, q):
        return [(p[i] if i < len(p) else 0)-(q[i] if i < len(q) else 0)
                for i in range(max(len(p), len(q)))]

    def div_series(p, q):
        out = []
        for i, a in enumerate(p):
            a -= sum(q[k]*out[i-k] for k in range(1, min(i+1, len(q))))
            out.append(a/q[0])
        return out

    rng = Random(6321)
    for rep in range(28):
        f = [F(rng.randrange(-4, 5)) for _ in range(12)]
        dphi = [F(1+rep % 5)] + [F(rng.randrange(-3, 4)) for _ in range(4)]
        num, jet = f, f
        for k in range(1, 9):
            # D=dphi. (P/D^(2k-1))'=(P'D-(2k-1)PD')/D^(2k).
            num = sub(mul(deriv(num), dphi),
                      [(2*k-1)*a for a in mul(num, deriv(dphi))])
            jet = deriv(div_series(jet, dphi))
            check("32 repeated integration by parts",
                  jet[0] == num[0]/dphi[0]**(2*k), (rep, k))


def families():
    # Equation (28): exact product and an independent check on polynomials.
    prod = F(1)
    for n in range(1, 301):
        prod /= 1-F(1, (n+1)**2)
        check("28 dimension-free product", prod == F(2*(n+1), n+2) < 2, n)
    rng = Random(1453)
    for n in range(1, 6):
        exps = list(product(range(3), repeat=n))
        for trial in range(8):
            coeff = [F(rng.randint(-9, 9)) for _ in exps]
            vals = [F(rng.choice([-1, 1]), k+2) for k in range(n)]
            value = F()
            for c, powers in zip(coeff, exps):
                for z, power in zip(vals, powers):
                    c *= z**power
                value += c
            # Orthogonal monomials give exactly this torus L2 norm.
            sq = sum(c*c for c in coeff)
            check("28 finite polynomial evaluation",
                  value**2 <= F(2*(n+1), n+2)*sq, (n, trial))
    # The operator norm of a symmetric neighborhood sum is at most the degree.
    for n in range(1, 23):
        for b in range(4):
            graph = [[int(abs(i-k) <= b) for k in range(n)] for i in range(n)]
            deg = max(map(sum, graph))
            v = [complex(rng.randint(-4, 4), rng.randint(-4, 4)) for _ in range(n)]
            total = sum(v[i]*v[k].conjugate()*graph[i][k]
                        for i in range(n) for k in range(n))
            check("31 neighbor sum", abs(total) <= deg*sum((a*a.conjugate()).real
                  for a in v), (n, b))


def pressure_and_exponents():
    # A locally constant potential on a full shift, not a geodesic flow.
    # Products of squared ray weights have total Z^R. Damping a single
    # symbol suffices, even when an undamped periodic word survives.
    for p in ([F(1, 3), F(2, 3)], [F(1, 2), F(1, 3), F(1, 6)]):
        for atten in (F(1, 4), F(3, 4), F(1)):
            w = [p[0]*atten] + p[1:]
            for R in range(1, 7):
                total = F(0)
                for word in product(range(len(p)), repeat=R):
                    term = F(1)
                    for i in word:
                        term *= w[i]
                    total += term
                check("8-9 pressure model", total == sum(w)**R
                      and ((total < 1) == (atten < 1)), (p, atten, R))
    # Rational samples of the margins in (32), (33), (35), (39), (40).
    # p denotes p_{lambda_0 a}. The samples do not compute flow pressure.
    for d, p, share, scale in product([2, 3, 7, 16], [F(1, 250), F(1, 2), F(7)],
                                     [F(1, 10), F(1, 3), F(49, 100)], [1, F(3, 2), 3]):
        sigma = p*share/scale
        margin = p-2*scale*sigma
        K = F(d-1, 1)/margin + F(1, 7)
        eps = (margin-(d-1)/K)/4
        delta, eta = eps/12, K*eps/6
        check("35-39 strict strip margin", eps > 0 and eps/3+eta/K+4*delta < eps
              and d-1-K*(margin-3*eps) < 0, (d, p, sigma, K, scale))
        theta = F(7, 16)
        beta = (K*sigma+F(1, 10))/theta
        check("40 smoothing at the strip edge",
              K*sigma < theta*beta < beta/2 and 1-2*theta > 0, (theta, beta, K, sigma))
        floor = ceil(p)+3
        moment = int(3/eta)+1
        A1 = moment*floor*K+3
        for Cg in [1, 4, 18]:
            q = ceil(2*(A1+2*moment*K*(Cg+1)+moment+2))
            m = ceil((d*F(1, 2)+2+K*Cg+K*sigma)/(1-2*theta))
            check("21 and 32-33 exponential budgets",
                  q*(1-theta) > A1+2*moment*K*(Cg+1)+moment+1
                  and A1 > moment*floor*K+2 and 1-eta*moment < -2
                  and (1-2*theta)*(m+1) > d*F(1, 2)+K*sigma+K*Cg+1, (K, q, Cg))


def local_sampling_and_lists():
    # Test grid orthogonality in (26) by integer congruences. A surviving
    # frequency in the reconstruction must equal the input frequency.
    for level in range(6):
        n = 8*(2**level)
        for k in range(-n//8, n//8+1):
            hits = [i for i in range(-n//3, n//3+1) if 3*abs(i) < n and (i-k) % n == 0]
            check("26 no aliases", hits == [k], (n, k, hits))
    for n in range(1, 81):
        squares = [F(2*k+1, 4*n*n) for k in range(n)]
        prod = F(1)
        for x in squares:
            prod *= 1-x
        check("28 square-summable ball", sum(squares) == F(1, 4)
              and prod >= 1-sum(squares) and 1/prod <= F(4, 3), n)
    # A finite set model: nonidentical lists may have the same union.
    # A witness for different unions gives a derivative of one sign.
    rays = [{0}, {1}, {0, 1}, {1, 2}]
    weights = [F(1, 2), F(4, 5), F(2, 3), F(5, 7)]
    for order in (1, 2, 3):
        groups = {}
        for seq in product(range(len(rays)), repeat=order):
            union = frozenset().union(*(rays[i] for i in seq))
            weight = F(1)
            for i in seq:
                weight *= weights[i]
            groups.setdefault(union, []).append((seq, weight))
        deg = max(map(len, groups.values()))
        total = sum(sum(w for _, w in group)**2 for group in groups.values())
        check("31 opposite-list degree", total <= deg*sum(a*a for a in weights)**order, order)
        for a, b in product(groups, repeat=2):
            if a == b:
                continue
            x = min(a ^ b)
            def variation(seq):
                return sum(F(i+1, 5) for i in seq if x in rays[i])
            check("25 signed coverage", all(abs(variation(u)-variation(v)) >= F(1, 5)
                  for u, _ in groups[a] for v, _ in groups[b]), (a, b, x))


def pencil_and_energy():
    # (38) exact complex arithmetic on dyadic data.
    for r, nu, a, A in product([4, 16, 64], [-1, -0.25, 0, 0.5], [0, 1, 4], [0, 1, 25]):
        h = 1/r
        lam = r+1j*nu
        Q = -(1+1j*h*nu)*a/2
        z = 2j*h*nu-h*h*nu**2
        P = A-lam**2-1j*lam*a
        check("38 complex scaling",
              h*h*P == h*h*A-1+2j*h*Q-z and
              -0.5j*h*P == -0.5j/h*(h*h*A-1)+Q+0.5j*z/h,
              (r, nu, a, A))
    # Noncommuting 2 by 2 matrices in the low-frequency split.
    def add(x, y):
        return tuple(a+b for a, b in zip(x, y))

    def scale(c, x):
        return tuple(c*a for a in x)

    for r, nu, c in product((2, 4, 8), (-0.5, 0, 0.25), (-1, 0, 1)):
        z = nu-1j*r
        damp = lambda x: (2*x[0]+c*x[1], c*x[0]+2*x[1])
        A = lambda x: (x[0], 4*r*r*x[1])
        B = lambda x: add(scale(z, x), damp(x))
        P = lambda x: add(A(x), scale(z, B(x)))
        fl, fh, w = (1+2j, 0), (0, -3j), (2j, 1-1j)
        u = add(scale(1/z, fl), w)
        g = add(P(w), add(scale(-1, B(fh)), scale(1/z, A(fl))))
        rhs = add(g, B(add(fl, fh)))
        check("41 noncommuting split",
              all(close(x, y) for x, y in zip(P(u), rhs)), (r, nu, c))
    # Positive-time convolution with the backwards scalar smoothing kernel.
    for k, t, rate in product([1, 2, 4, 6], [0.5, 1.5], [-1.0, -0.125, 0.0]):
        # Integrate on [0,28] with a composite Simpson rule.
        n = 5600
        val = 0.0
        for j in range(n+1):
            w = j*28/n
            c = 1 if j in (0, n) else 4 if j % 2 else 2
            val += c*w**(k-1)*exp(-2*w)*exp(rate*(t+w))
        val *= 28/(3*n*factorial(k-1))
        check("7.3 inverse-transform factor",
              close(val, exp(rate*t)*(2-rate)**(-k), 3e-9), (k, t, rate))


def control_checks():
    def sinc(x):
        return 1.0 if x == 0 else sin(x)/x

    for T, n in product([1, 0.5, 0.125], [1, 2, 3, 10]):
        for arg in [0, 1, -2, 9, 23]:
            xi = arg*n/T
            def box(s):
                return 1 if xi == 0 else (cmath.exp(1j*xi*s)-1)/(1j*xi*s)
            actual = box(T/2)*box(T/(2*n))**n
            proposed = cmath.exp(1j*xi*T/2)*sinc(xi*T/4)*sinc(xi*T/(4*n))**n
            check("45 modulated box convolution", close(actual, proposed), (T, n, arg))

    for a, l in product([1, 2, 3], [0, 1, 2, 7, 16]):
        # Sample constants for (43)-(45), in logarithmic coordinates.
        T = 2.0**(-l)
        D = 2048.0
        lam = D*log(2/T)/T
        N = ceil(lam)
        rho = 4*N/(T*lam**2)
        logloss = log(100)+a*lam+N*log(rho)
        check("43-45 sample absorption", T*lam >= 20*log(lam)
              and log(rho) < -a-2 and logloss < -log(2), (a, l))
    for T, t, dist in product([F(1), F(1, 3), F(1, 8)], [F(0), F(1, 2), F(1)],
                              [F(1, 4), F(2), F(7, 3)]):
        imag = T*(t-F(1, 2))
        cost = ((T/2)**2+imag**2)/(T/2)
        alpha = dist/(2*cost)
        check("46 weighted heat estimate",
              cost*alpha**2-alpha*dist == -dist**2/(4*cost)
              <= -dist**2/(4*T), (T, t, dist))

    # One actuator for two distinct eigenvalues. The exact finite-time
    # Gramian has off-diagonal terms; this tests the sign of the adjoint.
    for T, freq in product([0.5, 1, 2], [(0, 1), (1, 4), (4, 9)]):
        def integ(v):
            return T*cmath.exp(-1j*v*T/2)*sinc(v*T/2)
        off = integ(freq[0]-freq[1])
        det = T*T-abs(off)**2
        target = [1-1j, 2+3j]
        coef = [(T*target[0]-off*target[1])/det,
                (T*target[1]-off.conjugate()*target[0])/det]
        # Time quadrature of W(W* coef), independently of the formula for WW*.
        n = 800
        out = [0j, 0j]
        for k in range(n+1):
            t = T*k/n
            weight = (1 if k in (0, n) else 2 if k % 2 == 0 else 4)*T/(3*n)
            control = 1j*sum(cmath.exp(1j*(T-t)*v)*c for v, c in zip(freq, coef))
            for j, v in enumerate(freq):
                out[j] += -1j*weight*cmath.exp(-1j*(T-t)*v)*control
        check("8.3 exact control model", det > 0 and
              all(close(x, y, 5e-9) for x, y in zip(out, target)), (T, freq, out))


def fourier_blocks():
    # Section 8.4. The scalar phase drops out of the modulus.
    for r in [4, 8, 16, 32]:
        step = r/log(r)
        check("8.4 block gap", r*r + (r-1)*step < 2*r*r, r)
        coeff = [factorial(r-1)//(factorial(j)*factorial(r-1-j))
                 for j in range(r)]
        check("8.4 packet norm", r*sum(x*x for x in coeff) >= 4**(r-1), r)
        for frac in [0, 0.25, 0.5, 1]:
            t = frac*pi/(4*step)
            x = pi/2
            val = sum(b*cmath.exp(1j*((r+j)*x-(r*r+j*step)*t))
                      for j, b in enumerate(coeff))/2**(r-1)
            expected = (abs(1+cmath.exp(1j*(x-step*t)))/2)**(r-1)
            check("8.4 block translation", close(abs(val), expected) and
                  expected <= (abs(1+cmath.exp(1j*pi/4))/2)**(r-1)+1e-14,
                  (r, frac))


def tube_checks():
    for d, x in product(range(2, 13), range(2, 25)):
        # e^r=x. The volume and transport expressions are all rational.
        x = F(x)
        m = d-1
        s, c = (x-1/x)/2, (x+1/x)/2
        t, q = s/c, c/s
        J = c*s**(d-2)
        jlog = t+(d-2)*q
        blog = -m*q/2
        phi_lap = 1/c**2 + jlog*t
        check("47 tube volume and eikonal",
              J/s**m == q and t*q == 1 and t*t + 1/c**2 == 1, (d, x))
        check("48 tube transport", phi_lap == m and
              2*t*blog+phi_lap == 0, (d, x))
        # Product rule for Delta(b F(log sinh r))/b, checked on three jets.
        for v, first, second in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
            b2 = blog**2 + m/(2*s**2)
            lhs = (b2+jlog*blog)*v + (2*blog*q-1/s**2+jlog*q)*first + q*q*second
            rhs = (m*(4-m)*q*q/4-m)*v+2*(1-q*q)*first+q*q*second
            check("48 tube amplitude Laplacian", lhs == rhs, (d, x, v, first, second))

    # Evaluate the complete residual on a smooth real bump in scaled y.
    # The first and second terms are respectively imaginary and real.
    for d in [2, 3, 5, 9]:
        errors = []
        for L in [12, 24, 48]:
            h = exp(-L)
            m = d-1
            norm = first = second = full = 0.0
            for k in range(800):
                u = (k+0.5)/800
                v = 0.1 + 0.2*u
                g = u*(1-u)
                F0 = exp(-1/g)
                a = (1-2*u)/g**2
                ap = -2/g**2-2*(1-2*u)**2/g**3
                Fy = -F0*a/(0.2*L)
                Fyy = F0*(ap+a*a)/(0.2*L)**2
                q2 = 1+exp(2*L*v)
                lap = q2*Fyy + 2*(1-q2)*Fy + (m*(4-m)*q2/4-m)*F0
                norm += F0**2
                first += (2*h*Fy)**2
                second += (h*h*lap)**2
                # Independently differentiate bF in r using y'=coth r.
                q = sqrt(q2)
                dr = q*(Fy-m*F0/2)
                dr2 = (1-q2)*(Fy-m*F0/2)+q2*(Fyy-m*Fy+m*m*F0/4)
                conjugated = (-1j*h*(2*dr/q+m*F0)
                              -h*h*(dr2+(1/q+(m-1)*q)*dr))
                full += abs(conjugated)**2
            errors.append(sqrt(second/first))
            check("48 finite residual quadrature",
                  close(sqrt(full/norm)*L/h, sqrt((first+second)/norm)*L/h), (d, L))
        check("48 shrinking relative remainder", errors[0] > errors[1] > errors[2]
              and errors[-1] < 1e-6, (d, errors))


def time_averaging():
    # Finite Fourier series model for (50): orthonormal DFT and the
    # finite-difference version of moving a time derivative to the cutoff.
    for n, m in product([8, 12, 19, 28], [0, 1, 3, 5]):
        z = cmath.exp(2j*pi/n)
        cutoff = [sin(pi*k/n)**4 for k in range(n)]
        vals = [cutoff[k]*z**(-m*k) for k in range(n)]
        def dft(x, ell):
            return sum(v*z**(ell*k) for k, v in enumerate(x))/sqrt(n)
        coeff = [dft(vals, ell) for ell in range(n)]
        lhs = sum(abs((1-z**(ell-m))*coeff[ell])**2 for ell in range(n))
        rhs = sum(abs(cutoff[k]-cutoff[k-1])**2 for k in range(n))
        check("50 Plancherel mass", close(sum(abs(x)**2 for x in coeff),
              sum(x*x for x in cutoff)), (n, m))
        check("50 cutoff difference", close(lhs, rhs), (n, m))
    # Unknown frequency chosen from a good interval. Test the weighted
    # averaging principle with nonuniform masses on that interval.
    rng = Random(2318)
    for n in range(2, 18):
        weights = [F(rng.randint(1, 15)) for _ in range(n)]
        costs = [F(rng.randint(0, 50)) for _ in range(n)]
        total = sum(w*c for w, c in zip(weights, costs))
        stop = next(i for i in range(1, n+1) if 2*sum(weights[:i]) >= sum(weights))
        check("50-51 simultaneous selection", min(costs[:stop]) <=
              2*total/sum(weights), n)


def cone_and_decay_checks():
    # Section 9.2. Only the powers in the estimates are tested.
    for d in (2, 3, 4, 8, 17, 50, 128, 1000):
        delta = F(1, 20*(d+1))
        rho = 2*delta
        check("9.2 cone exponents", (d-1)*delta > (d-1)*delta/2 > 0
              and rho > delta and 1-2*delta-d*rho == F(9, 10)
              and 2-rho*(F(d-1, 2)+2) > 1, d)
    # For t = k^6 the two logarithmic thresholds are k^2 and k^3.
    for k in range(1, 32):
        n = 0
        while 2**n <= k:
            x = F(k**3, 2**n)
            check("55 intermediate bands", x >= k**6/x**2 == 4**n,
                  (k, n))
            n += 1


def obstruction_checks():
    for k in range(1, 14):
        eps = 2.0**(-k)
        x, y = 1, -1j*eps
        residual = (eps*y, eps*x-1j*y)
        check("obstruction: two-mode residual", residual == (-1j*eps**2, 0), k)
        for a, b, t in product([-2, 0, 1], [-1j, 0, 2], [-3, -2, -1, 0, 0.5, 2, 4]):
            if not a and not b:
                continue
            n = sqrt(abs(a)**2+abs(b)**2)
            res = sqrt(abs(eps*(b-t*a))**2+abs(eps*(a-t*b))**2)
            check("obstruction: conservative estimates",
                  n <= 3*abs(b)+res/eps + 1e-14, (k, a, b, t))
    for mu, a, sign in product([9, 25, 80], [0.25, 1, 4], [-1, 1]):
        lam = sign*sqrt(mu-a*a/4)-1j*a/2
        check("obstruction: constant damping", close(mu-lam**2-1j*lam*a, 0)
              and lam.imag == -a/2, (mu, a, sign))


def main():
    geometric_transport()
    polynomials()
    families()
    pressure_and_exponents()
    local_sampling_and_lists()
    pencil_and_energy()
    control_checks()
    fourier_blocks()
    tube_checks()
    time_averaging()
    cone_and_decay_checks()
    obstruction_checks()
    for name, count in results.items():
        print("{:5d}  {}".format(count, name))
    print("PASS: {} finite checks in {} groups".format(sum(results.values()), len(results)))
    print("No analytic theorem or prevalence assertion is certified by this script.")


if __name__ == "__main__":
    main()
