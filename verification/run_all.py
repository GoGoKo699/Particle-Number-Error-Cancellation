#!/usr/bin/env python3
"""Finite corroboration of particle-number-preserving dephasing inversion.

These tests do not constitute proofs of the scaling or optimality theorems.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb

import numpy as np
from numpy.polynomial.chebyshev import cheb2poly, chebval
from scipy.linalg import expm
from scipy.optimize import linprog

CHECKS = Counter()


def check(condition, suite, message=""):
    if not bool(condition):
        raise AssertionError(f"{suite}: {message}")
    CHECKS[suite] += 1


def close(a, b, suite, message="", atol=1e-8, rtol=1e-8):
    check(np.allclose(a, b, atol=atol, rtol=rtol), suite, message)


def choose(n, k):
    return comb(n, k) if n >= 0 and 0 <= k <= n else 0


def masks(m):
    return np.array(list(product((-1., 1.), repeat=m)))


def subsets(m, r, even_only=False):
    return [s for k in range(r + 1) if not even_only or k % 2 == 0
            for s in combinations(range(m), k)]


def moment_matrix(signs, support):
    return np.array([np.prod(signs[:, list(s)], axis=1) for s in support])


def moment_target(t, support):
    return np.array([np.prod(t[list(s)]) for s in support])


def cheb(r, value):
    return chebval(value, [0.] * r + [1.])


def cheb_mix(t, r, signs):
    """Full enumeration only for checking the O(m) conditional sampler."""
    T = max(t)
    if r == 0:
        return np.prod((1 + signs * 0.) / 2, axis=1), 1.
    x = np.cos(np.pi * np.arange(r + 1) / r)
    w = np.array([np.prod([(T - x[l]) / (x[j] - x[l])
                           for l in range(r + 1) if l != j])
                  for j in range(r + 1)])
    component = [np.prod((1 + signs * (xj * t / T)) / 2, axis=1) for xj in x]
    return np.array(component).T @ w, np.sum(abs(w))


def even_cheb_mix(t, k, signs):
    """The k+1 nonnegative conditional mean nodes of the sector construction."""
    T = max(t)
    if k == 0:
        return np.prod((1 + signs * 0.) / 2, axis=1), 1.
    u = (1 + np.cos(np.pi * np.arange(k + 1) / k)) / 2
    w = np.array([np.prod([(T*T-u[l])/(u[j]-u[l])
                           for l in range(k+1) if l != j]) for j in range(k+1)])
    component = [np.prod((1 + signs * (np.sqrt(uj)*t/T))/2, axis=1) for uj in u]
    return np.array(component).T @ w, np.sum(abs(w))


def signed_lp(A, y, suite="finite_lp"):
    """Primal signed variables plus an independently solved bounded dual."""
    n = A.shape[1]
    primal = linprog(np.ones(2 * n), A_eq=np.concatenate((A, -A), axis=1),
                     b_eq=y, bounds=(0, None), method="highs")
    check(primal.success, suite, primal.message)
    q = primal.x[:n] - primal.x[n:]
    close(A @ q, y, suite, "primal moment residual")
    close(np.sum(abs(q)), primal.fun, suite, "primal signed norm")
    dual = linprog(-y, A_ub=np.concatenate((A.T, -A.T), axis=0),
                   b_ub=np.ones(2 * n), bounds=[(None, None)] * len(y), method="highs")
    check(dual.success, suite, dual.message)
    check(np.max(abs(A.T @ dual.x)) <= 1 + 1e-7, suite, "bounded dual witness")
    close(-dual.fun, primal.fun, suite, "primal-dual objective equality", atol=1e-7)
    return primal.fun, q


def exchangeable_matrix(m, sizes):
    """Rows are averaged sign products conditional on exact Hamming weight h."""
    return np.array([[sum((-1) ** j * choose(h, j) * choose(m - h, s - j)
                          for j in range(s + 1)) / comb(m, s)
                      for h in range(m + 1)] for s in sizes])


def uniform_class_distribution(signs, h):
    m = signs.shape[1]
    return (np.sum(signs < 0, axis=1) == h) / comb(m, h)


def pair_mass(m, t, signs, singleton=None):
    """Pair-exact signed measure; optional prescribed common singleton mean."""
    a2 = (m % 2 / m) ** 2
    b = (1 + (m - 1) * t ** 2) / m
    c = (b - a2) / (1 - a2)
    sing = 0. if singleton is None else singleton
    qp = (c + sing) / 2 * uniform_class_distribution(signs, 0)
    qp += (c - sing) / 2 * uniform_class_distribution(signs, m)
    qn = .5 * (uniform_class_distribution(signs, m // 2)
               + uniform_class_distribution(signs, (m + 1) // 2))
    return qp + (1 - c) * qn, 2 * c - 1


def exact_pair_fraction(m, t):
    """Exact rational arithmetic for k=1, including odd-size balance classes."""
    S = list(product((-1, 1), repeat=m))
    a2 = Fraction(m % 2, m) ** 2
    b = (1 + (m - 1) * t ** 2) / m
    c = (b - a2) / (1 - a2)
    q = []
    for s in S:
        h = sum(x < 0 for x in s)
        u = c / 2 if h in (0, m) else Fraction(0)
        for h0 in (m // 2, (m + 1) // 2):
            if h == h0:
                u += (1 - c) / (2 * comb(m, h0))
        q.append(u)
    return S, q, 2 * c - 1


def check_moments():
    suite = "mask_moments"
    for m in range(2, 9):
        signs = masks(m)
        for r in range(0, min(m, 5) + 1):
            S = subsets(m, r)
            A = moment_matrix(signs, S)
            for t in (np.exp(np.linspace(.02, .20, m)), np.full(m, 1.24), np.ones(m)):
                q, gamma = cheb_mix(t, r, signs)
                close(A @ q, moment_target(t, S), suite, f"m={m},r={r}")
                check(np.sum(abs(q)) <= gamma + 1e-9, suite, "latent signed budget")
                close(gamma, cheb(r, max(t)), suite, "Chebyshev signed budget")
                close(np.sum(q), 1., suite, "signed normalization")
    # Check the actual k+1-node even-sector sampler as well as the
    # general-degree r+1-node variant above.
    for m in range(2,9):
        signs=masks(m)
        for k in range(1,m//2+1):
            S=subsets(m,2*k,even_only=True)
            A=moment_matrix(signs,S)
            for t in (np.exp(np.linspace(.02,.20,m)),np.full(m,1.24),np.ones(m)):
                q,gamma=even_cheb_mix(t,k,signs)
                close(A@q,moment_target(t,S),suite,"even-sector moments")
                close(np.sum(q),1.,suite,"even-sector signed mass")
                check(np.sum(abs(q))<=gamma+1e-9,suite,"even-sector latent budget")
                close(gamma,cheb(2*k,max(t)),suite,"even-sector Chebyshev budget")
    # Full set of Walsh moments uniquely specifies the ordinary product inverse.
    for m in range(2, 7):
        signs = masks(m)
        t = np.exp(np.linspace(.04, .15, m))
        q, _ = cheb_mix(t, m, signs)
        close(q, np.prod((1 + signs * t) / 2, axis=1), suite, "full degree product")
        close(np.sum(abs(q)), np.prod(t), suite, "full degree product norm")


def check_pair_and_even_lps():
    for m in range(2, 9):
        signs = masks(m)
        t = 1.24
        for k in range(1, m // 2 + 1):
            suite = "finite_lp"
            S = subsets(m, 2 * k, even_only=True)
            A = moment_matrix(signs, S)
            y = moment_target(np.full(m, t), S)
            full, q = signed_lp(A, y)
            E = exchangeable_matrix(m, list(range(0, 2 * k + 1, 2)))
            sym, w = signed_lp(E, np.array([t ** j for j in range(0, 2 * k + 1, 2)]))
            close(full, sym, suite, "exchangeable Hamming reduction", atol=1e-7)
            qsym = sum(w[h] * uniform_class_distribution(signs, h) for h in range(m + 1))
            close(A @ qsym, y, suite, "exchangeable lift")
            close(np.sum(abs(qsym)), sym, suite, "exchangeable norm")
            check(full <= cheb(2 * k, t) + 1e-8, suite, "Chebyshev upper")
            # Any signed Pauli decomposition is also a signed CPTP decomposition.
            eig, mult = johnson_eigenvalues(m, k, t)
            general = np.dot(abs(eig), mult) / comb(m, k)
            check(general <= full + 1e-7, suite, "CPTP lower bound")
            if k == 1:
                q0, exact = pair_mass(m, t, signs)
                close(full, exact, suite, "exact pair optimum")
                close(A @ q0, y, suite, "explicit pair construction")
                close(np.sum(abs(q0)), exact, suite, "pair construction norm")
                if m % 2 == 0:
                    close(general, full, suite, "even m: equality of control models")
                else:
                    check(general < full - 1e-8, suite, "odd m: strict separation")
                # Singleton constraints are not needed by fixed-number sectors,
                # but can be imposed at the same cost for pair-only instances.
                S1 = subsets(m, 2)
                A1 = moment_matrix(signs, S1)
                y1 = moment_target(np.full(m, t), S1)
                opt1, _ = signed_lp(A1, y1)
                qp, g = pair_mass(m, t, signs, singleton=t)
                close(opt1, exact, suite, "pair + singleton optimum")
                close(A1 @ qp, y1, suite, "nonzero singleton construction")
                close(np.sum(abs(qp)), g, suite, "nonzero singleton norm")
    suite = "exact_pair_rationals"
    for m in range(2, 9):
        for t in (Fraction(1), Fraction(6, 5), Fraction(3, 2)):
            S, q, gamma = exact_pair_fraction(m, t)
            check(sum(q) == 1, suite, "normalization")
            check(sum(abs(u) for u in q) == gamma, suite, "exact signed norm")
            for i, j in combinations(range(m), 2):
                check(sum(u * s[i] * s[j] for s, u in zip(S, q)) == t ** 2,
                      suite, "exact pair moment")
            a2 = Fraction(m % 2, m) ** 2
            witness = [2 * (Fraction(sum(s), m) ** 2 - a2) / (1 - a2) - 1 for s in S]
            check(max(abs(v) for v in witness) == 1, suite, "exact witness bound")
            check(sum(u * v for u, v in zip(q, witness)) == gamma,
                  suite, "exact witness value")


def check_groups():
    suite = "independent_groups"
    t = 1.24
    for sizes in ((1, 1, 1), (2, 2, 2), (2, 3, 4), (1, 3, 5)):
        m = sum(sizes)
        for common_sign in (-1, 1):
            qs = []
            costs = []
            for size in sizes:
                sig = masks(size)
                if size == 1:
                    q = (1 + sig[:, 0] * common_sign * t) / 2
                else:
                    q, _ = pair_mass(size, t, sig, singleton=common_sign * t)
                close(np.sum(q), 1, suite)
                close(sig.T @ q, np.full(size, common_sign * t), suite)
                norm = np.sum(abs(q))
                check(norm >= t - 1e-9, suite)
                qs.append(q)
                costs.append(norm)
            qtot = qs[0]
            for q in qs[1:]:
                qtot = np.kron(qtot, q)
            S = subsets(m, 2, even_only=True)
            A = moment_matrix(masks(m), S)
            close(A @ qtot, moment_target(np.full(m, t), S), suite, "independent pair inverse")
            close(np.sum(abs(qtot)), np.prod(costs), suite, "product signed norm")
            check(np.sum(abs(qtot)) >= t ** len(sizes) - 1e-9, suite, "group obstruction")
            _, global_gamma = pair_mass(m, t, masks(m))
            check(np.sum(abs(qtot)) >= global_gamma - 1e-9, suite, "global optimum no worse")
    # Three cross-group pair equations enforce equal singleton magnitudes.
    for u in (-t, t, 1.1 * t, -.5 * t):
        v = t ** 2 / u
        w = t ** 2 / u
        if abs(u) == t:
            close(u * v, t ** 2, suite)
            close(u * w, t ** 2, suite)
            close(v * w, t ** 2, suite)
            close([u, v, w], np.full(3, np.sign(u) * t), suite)
        else:
            check(not np.isclose(v * w, t ** 2), suite, "incompatible varying means")


def sector_states(m, k):
    return [frozenset(s) for s in combinations(range(m), k)]


def schur_kernel(states, t):
    return np.array([[np.prod(t[list(s ^ u)]) for u in states] for s in states])


def johnson_eigenvalues(m, k, t):
    """Positive-sum version of the Johnson formula, avoiding cancellation."""
    u = t ** (-2) - 1
    vals, multiplicity = [], []
    for i in range(k + 1):
        # [x^(k-i)] (1+x)^(m-k-i) (1+(1+u)x)^(k-i)
        p = sum((1 + u) ** l * choose(k - i, l) * choose(m - k - i, k - i - l)
                for l in range(k - i + 1))
        vals.append(t ** (2 * k) * u ** i * p)
        multiplicity.append(choose(m, i) - choose(m, i - 1))
    return np.array(vals), np.array(multiplicity)


def jordan(Q):
    eigenvalues, vectors = np.linalg.eigh(Q)
    P = (vectors * np.maximum(eigenvalues, 0.)) @ vectors.T.conj()
    M = (vectors * np.maximum(-eigenvalues, 0.)) @ vectors.T.conj()
    return eigenvalues, P, M


def check_johnson_and_channels():
    suite = "johnson_spectrum"
    for m in range(2, 10):
        for k in range(1, min(m // 2, 3) + 1):
            d = comb(m, k)
            for t in (1.02, 1.24, 1.60):
                states = sector_states(m, k)
                Q = schur_kernel(states, np.full(m, t))
                vals, mult = johnson_eigenvalues(m, k, t)
                expanded = np.repeat(vals, mult)
                close(np.linalg.eigvalsh(Q), np.sort(expanded), suite,
                      f"m={m},k={k},t={t}", atol=1e-7)
                check(np.sum(mult) == d, suite, "multiplicity sum")
                close(np.dot(vals, mult), d, suite, "trace")
                for i, val in enumerate(vals):
                    check((-1) ** i * val > 0, suite, "alternating eigenvalue sign")
                # Compare directly against the original inclusion-Gram formula.
                u = t ** (-2) - 1
                orig = [t ** (2*k) * sum(u ** j * choose(k-i, j-i) * choose(m-j-i, k-j)
                                         for j in range(i,k+1)) for i in range(k+1)]
                close(vals, orig, suite, "equivalent Johnson formulas", atol=1e-7)
    suite = "jordan_channels"
    rng = np.random.default_rng(20261218)
    for m, k in ((2, 1), (3, 1), (4, 1), (5, 1), (4, 2), (5, 2), (6, 2), (6, 3)):
        t = 1.24
        states = sector_states(m, k)
        d = len(states)
        Q = schur_kernel(states, np.full(m,t))
        e, P, M = jordan(Q)
        alpha, beta = np.trace(P) / d, np.trace(M) / d
        plus, minus = P / alpha, M / beta
        close(P - M, Q, suite, "Jordan decomposition")
        close(alpha - beta, 1, suite, "trace preservation of signed sum")
        close(alpha + beta, np.sum(abs(e)) / d, suite, "normalized Choi trace norm")
        close(np.diag(plus), np.ones(d), suite, "positive channel diagonal")
        close(np.diag(minus), np.ones(d), suite, "negative channel diagonal")
        check(np.min(np.linalg.eigvalsh(plus)) >= -1e-8, suite, "positive Schur kernel PSD")
        check(np.min(np.linalg.eigvalsh(minus)) >= -1e-8, suite, "negative Schur kernel PSD")
        # Schur Choi matrix embeds its kernel on span{|x,x>}; build it explicitly
        # for the small cases to verify TP and normalized-Choi trace norm.
        if d <= 10:
            embed = np.zeros((d*d,d))
            embed[np.arange(d)*(d+1),np.arange(d)] = 1
            for kernel in (plus, minus):
                choi = embed @ kernel @ embed.T
                check(np.min(np.linalg.eigvalsh(choi)) >= -1e-8, suite, "Choi PSD")
                close(np.trace(choi.reshape(d,d,d,d),axis1=1,axis2=3), np.eye(d),
                      suite, "Choi TP partial trace")
            eC = np.linalg.eigvalsh(embed @ Q @ embed.T / d)
            close(np.sum(abs(eC)), alpha + beta, suite, "actual Choi norm")
        # Reference extension: the Schur multiplier operates on system only.
        psi = rng.normal(size=2*d)+1j*rng.normal(size=2*d)
        psi /= np.linalg.norm(psi)
        rho = np.outer(psi,psi.conj())
        noisy = np.kron(1/Q,np.ones((2,2))) * rho
        rp = np.kron(plus,np.ones((2,2))) * noisy
        rm = np.kron(minus,np.ones((2,2))) * noisy
        check(np.min(np.linalg.eigvalsh(rp)) >= -1e-8, suite, "CP on entangled input")
        check(np.min(np.linalg.eigvalsh(rm)) >= -1e-8, suite, "CP on entangled input (negative branch)")
        close(np.trace(rp), 1., suite)
        close(np.trace(rm), 1., suite)
        close(alpha*rp-beta*rm,rho,suite,"exact inverse with reference")
        if k == 1:
            # Uniform mixture of nontrivial cyclic Fourier phase ramps.
            z = np.exp(2j*np.pi*np.outer(np.arange(d), np.arange(1,d))/d)
            ramp = z @ z.conj().T / (d-1)
            close(ramp, minus, suite, "one-particle phase-ramp channel")
            b = (1+(m-1)*t*t)/m
            close(alpha+beta,2*b-1,suite,"one-particle CPTP norm")


def check_asymptotics():
    suite = "fixed_k_asymptotics"
    t = 1.24
    for k in range(1, 5):
        limit = (2*t*t-1)**k
        vals = []
        for m in (20, 100, 1000, 10000):
            e, mult = johnson_eigenvalues(m,k,t)
            norm = np.dot(abs(e),mult)/comb(m,k)
            vals.append(norm)
        check(abs(vals[-1]-limit)/limit < 0.002,suite,"CPTP norm tends to asserted limit")
        check(abs(vals[-1]-limit) < abs(vals[0]-limit),suite,"CPTP finite checks")
        for i in range(k+1):
            # Each eigen-sector's limiting normalized absolute contribution.
            lim_i = comb(k,i)*t**(2*(k-i))*(t*t-1)**i
            close(abs(e[i])*mult[i]/comb(m,k), lim_i, suite,
                  "individual spectral-sector limit", atol=0.,rtol=.002)
        # Evaluate Chebyshev dual witness on the distinct-product moments,
        # reconstructing its coefficients in the finite Hamming-class basis.
        # This complements the collision argument using exchangeable classes.
        for m in (max(2*k,20), 60, 200):
            sizes=list(range(0,2*k+1,2))
            A=exchangeable_matrix(m,sizes)
            grid=(m-2*np.arange(m+1))/m
            witness=cheb(2*k,grid)
            coeff=np.linalg.lstsq(A.T,witness,rcond=None)[0]
            close(A.T@coeff,witness,suite,"finite witness representation",atol=1e-7)
            check(np.max(abs(A.T@coeff)) <= 1+1e-7,suite,"bounded witness")
            objective=np.dot(coeff,np.array([t**j for j in sizes]))
            check(objective <= cheb(2*k,t)+1e-7,suite,"dual witness below upper")
            # Union bound on repeated indices in (mean sign)^j, with
            # arbitrary constrained signed moments t^s for s even.
            mono = cheb2poly([0.] * (2*k) + [1.])
            collision_constant = sum(abs(c)*t**j*j*(j-1)/2
                                     for j,c in enumerate(mono))
            check(abs(cheb(2*k,t)-objective) <= collision_constant/m+1e-7,
                  suite,"explicit finite collision bound")
            optimum,_ = signed_lp(A, np.array([t**j for j in sizes]), suite)
            check(objective <= optimum+1e-7, suite, "dual witness lower")
            check(optimum <= cheb(2*k,t)+1e-7, suite, "Chebyshev upper")
        print(f"k={k}: CPTP norm at m=10000 = {vals[-1]:.9g}, limit = {limit:.9g}")


def sector_hamiltonian(states, m, variant, interaction=True):
    """Restriction of number-conserving XY exchange + density interactions."""
    d = len(states)
    index = {s: i for i, s in enumerate(states)}
    H = np.zeros((d,d),dtype=complex)
    for col,s in enumerate(states):
        H[col,col] = sum(((-1)**i)*(.16+.10*variant)*int(i in s) for i in range(m))
        if interaction:
            H[col,col] += sum((.35+.17*variant)*int(i in s and i+1 in s)
                              for i in range(m-1))
        for i in range(m-1):
            if (i in s) != (i+1 in s):
                u = s ^ {i,i+1}
                H[index[u],col] += .49 + (.11+.04*variant)*i
    return H


def check_multislice():
    suite = "interacting_multislice"
    m,k,L = 5,2,2
    states = sector_states(m,k)
    d=len(states)
    ref=2
    rng=np.random.default_rng(20261218)
    psi=rng.normal(size=d*ref)+1j*rng.normal(size=d*ref)
    psi/=np.linalg.norm(psi)
    rho=np.outer(psi,psi.conj())
    H=[sector_hamiltonian(states,m,v) for v in range(L)]
    U=[expm(-1j * (.53+.21*v) * H[v]) for v in range(L)]
    for v in range(L):
        close(H[v],H[v].conj().T,suite,"Hermiticity")
        close(U[v]@U[v].conj().T,np.eye(d),suite,"unitarity")
        H0=sector_hamiltonian(states,m,v,interaction=False)
        check(np.linalg.norm(H[v]@H0-H0@H[v]) > 0.1,suite,"genuine interaction")
    check(np.linalg.norm(U[0]@U[1]-U[1]@U[0])>0.01,suite,"noncommuting slices")
    t=np.exp(np.linspace(.025,.12,m*L)).reshape(L,m)
    kernels=[schur_kernel(states,t[v]) for v in range(L)]
    # Each coherence differs at no more than 2k sites per slice.
    check(max(len(s^u) for s in states for u in states)==2*k,suite,"bounded path hit")
    def step(data,v,sign=None):
        fullU=np.kron(U[v],np.eye(ref))
        data=fullU@data@fullU.conj().T
        if sign is None:
            return data
        phase=np.array([np.prod(sign[list(s)]) for s in states])
        return np.kron(np.outer(phase,phase)/kernels[v],np.ones((ref,ref)))*data
    ideal=rho
    raw=rho
    for v in range(L):
        ideal=step(ideal,v)
        raw=step(raw,v,np.ones(m))
    check(np.linalg.norm(raw-ideal)>0.01,suite,"noise changes output")
    sigma=masks(m*L)
    q,gamma=even_cheb_mix(t.ravel(),k*L,sigma)
    close(gamma,cheb(2*k*L,max(t.ravel())),suite,"correlated correction budget")
    # Compute every spacetime-mask branch; this tests the path identity without
    # assuming the correction can be moved through either noncommuting slice.
    recovered=np.zeros_like(rho)
    for sign,w in zip(sigma,q):
        datum=rho
        for v in range(L):
            datum=step(datum,v,sign[v*m:(v+1)*m])
        recovered += w*datum
    close(recovered,ideal,suite,"all-mask correlated spacetime inverse",atol=1e-8)
    close(np.trace(recovered),1,suite,"trace")
    # Compare independent slice-by-slice cancellation (correlated sites inside
    # each slice), which can be cheaper than one global spacetime mixture.
    separate=rho
    cost=1.
    for v in range(L):
        qv,gv=even_cheb_mix(t[v],k,masks(m));cost*=gv
        separate=sum(w*step(separate,v,sig) for w,sig in zip(qv,masks(m)))
    close(separate,ideal,suite,"separate-slice inverse")
    print(f"Interacting two-slice case: d={d}, reference={ref}, masks={len(q)}, global latent norm={gamma:.9g}, separate latent norm={cost:.9g}, error={np.max(abs(recovered-ideal)):.3e}")


def main():
    check_moments()
    check_pair_and_even_lps()
    check_groups()
    check_johnson_and_channels()
    check_asymptotics()
    check_multislice()
    for suite, n in CHECKS.items():
        print(f"{suite}: {n} checks passed")
    print(f"TOTAL: {sum(CHECKS.values())} checks passed across {len(CHECKS)} suites")
    m=100;t=np.exp(.1);b=(1+(m-1)*t*t)/m
    print(f"m=100,k=1,lambda=.05: optimal Pauli signed norm={2*b-1:.12g}; standard variance budget={(2*b-1)**2:.12g}; independent-site budget={t**(2*m):.12g}")


if __name__ == "__main__":
    main()
    # Independent exact symbolic checks for the five-site theorem.
    import runpy
    from pathlib import Path
    runpy.run_path(str(Path(__file__).with_name("verify_phase_optimum.py")), run_name="__main__")
