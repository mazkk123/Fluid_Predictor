"""
    Parallel particle operators shared by all solvers.

    Densities are normalised: delta = density / rest density, so fluids with
    different rest densities can touch without spurious pressure. `off, nb` are
    the neighbour lists, `Wp` and `G` the kernel value and gradient per pair and
    `gL` the wall gradient. `ir` is 1 / rest density.
"""
import math

import numpy as np
from numba import njit, prange

from .kernels import W, dW

J = dict(cache=True, parallel=True, fastmath=True)


@njit(**J)
def pairs(x, off, nb, h, kind):
    n = len(off) - 1
    Wp = np.empty(len(nb), np.float32)
    G = np.empty((len(nb), 3), np.float32)
    for i in prange(n):
        for k in range(off[i], off[i + 1]):
            j = nb[k]
            a, b, c = x[i, 0] - x[j, 0], x[i, 1] - x[j, 1], x[i, 2] - x[j, 2]
            r = math.sqrt(a * a + b * b + c * c)
            Wp[k] = W(r, h, kind)
            d = dW(r, h, kind) / r if r > 1e-9 else 0.0
            G[k, 0], G[k, 1], G[k, 2] = a * d, b * d, c * d
    return Wp, G


@njit(**J)
def density(off, nb, Wp, V, w0, lam):
    n = len(off) - 1
    out = np.empty(n)
    for i in prange(n):
        s = w0
        for k in range(off[i], off[i + 1]):
            s += Wp[k]
        out[i] = V * s + lam[i]
    return out


@njit(**J)
def diagonal(off, nb, G, V, gL, ir):
    """ response of a particle's own density to its own pressure """
    n = len(off) - 1
    out = np.empty(n)
    for i in prange(n):
        a, b, c, q = gL[i, 0], gL[i, 1], gL[i, 2], 0.0
        for k in range(off[i], off[i + 1]):
            g0, g1, g2 = V * G[k, 0], V * G[k, 1], V * G[k, 2]
            a += g0
            b += g1
            c += g2
            q += (g0 * g0 + g1 * g1 + g2 * g2) * ir[nb[k]]
        out[i] = (a * a + b * b + c * c) * ir[i] + q
    return out


@njit(**J)
def density_rate(v, off, nb, G, V, gL, bf):
    n = len(off) - 1
    out = np.empty(n)
    for i in prange(n):
        s = 0.0
        for k in range(off[i], off[i + 1]):
            j = nb[k]
            s += (v[i, 0] - v[j, 0]) * G[k, 0] + (v[i, 1] - v[j, 1]) * G[k, 1] + (v[i, 2] - v[j, 2]) * G[k, 2]
        out[i] = V * s + v[i, 0] * gL[i, 0] + v[i, 1] * gL[i, 1] + v[i, 2] * gL[i, 2] - bf[i]
    return out


@njit(**J)
def pressure_accel(p, off, nb, G, V, gL, ir):
    n = len(off) - 1
    out = np.empty((n, 3))
    for i in prange(n):
        a = b = c = 0.0
        for k in range(off[i], off[i + 1]):
            s = p[i] + p[nb[k]]
            a += s * G[k, 0]
            b += s * G[k, 1]
            c += s * G[k, 2]
        out[i, 0] = -ir[i] * (V * a + p[i] * gL[i, 0])
        out[i, 1] = -ir[i] * (V * b + p[i] * gL[i, 1])
        out[i, 2] = -ir[i] * (V * c + p[i] * gL[i, 2])
    return out


@njit(**J)
def jacobi(p, target, scale, a, off, nb, G, V, gL, diag, omega):
    """
        one relaxed sweep towards target + scale * rate(a) = 0 with p >= 0.
        returns the mean compression left before the sweep
    """
    n = len(off) - 1
    err = 0.0
    for i in prange(n):
        s = 0.0
        for k in range(off[i], off[i + 1]):
            j = nb[k]
            s += (a[i, 0] - a[j, 0]) * G[k, 0] + (a[i, 1] - a[j, 1]) * G[k, 1] + (a[i, 2] - a[j, 2]) * G[k, 2]
        s = V * s + a[i, 0] * gL[i, 0] + a[i, 1] * gL[i, 1] + a[i, 2] * gL[i, 2]
        res = target[i] + scale * s
        if p[i] > 0 or res > 0:
            err += abs(res)
        if diag[i] > 1e-12:
            p[i] = max(0.0, p[i] + omega * res / (scale * diag[i]))
        else:
            p[i] = 0.0
    return err / n


@njit(**J)
def forces(x, v, off, nb, Wp, G, V, h, delta, ir, mu, nu_art, gamma, gL, spacing, kinds, slip):
    """
        viscosity and surface tension. returns the acceleration and the largest
        viscous rate, which limits the time step
    """
    n = len(off) - 1
    out = np.zeros((n, 3))
    normal = np.zeros((n, 3))
    rate = 0.0
    eps = 0.01 * h * h
    if gamma > 0:
        for i in prange(n):
            for k in range(off[i], off[i + 1]):
                for c in range(3):
                    normal[i, c] += h * V * G[k, c]
            for c in range(3):
                normal[i, c] += h * gL[i, c]
    ck = 32.0 / (math.pi * h ** 9)
    for i in prange(n):
        a = b = c = q = 0.0
        t0 = t1 = t2 = 0.0
        for k in range(off[i], off[i + 1]):
            j = nb[k]
            d0, d1, d2 = x[i, 0] - x[j, 0], x[i, 1] - x[j, 1], x[i, 2] - x[j, 2]
            r2 = d0 * d0 + d1 * d1 + d2 * d2
            s = mu[i] + mu[j]
            m = 2.0 * mu[i] * mu[j] / s if s > 0 else 0.0
            m += 2.0 * nu_art / (ir[i] + ir[j])
            if slip > 0 and kinds[i] != kinds[j]:
                m *= 1.0 - slip
            xg = d0 * G[k, 0] + d1 * G[k, 1] + d2 * G[k, 2]
            f = 10.0 * m * V / (r2 + eps)
            vx = (v[i, 0] - v[j, 0]) * d0 + (v[i, 1] - v[j, 1]) * d1 + (v[i, 2] - v[j, 2]) * d2
            a += f * vx * G[k, 0]
            b += f * vx * G[k, 1]
            c += f * vx * G[k, 2]
            q -= f * xg
            if gamma > 0 and r2 > 1e-18:
                r = math.sqrt(r2)
                if 2 * r > h:
                    co = ck * (h - r) ** 3 * r ** 3
                else:
                    co = ck * (2 * (h - r) ** 3 * r ** 3 - h ** 6 / 64.0)
                kk = 2.0 / (delta[i] + delta[j])
                mj = V * 1000.0
                t0 -= kk * (mj * co * d0 / r + normal[i, 0] - normal[j, 0])
                t1 -= kk * (mj * co * d1 / r + normal[i, 1] - normal[j, 1])
                t2 -= kk * (mj * co * d2 / r + normal[i, 2] - normal[j, 2])
        out[i, 0] = a * ir[i] + gamma * t0
        out[i, 1] = b * ir[i] + gamma * t1
        out[i, 2] = c * ir[i] + gamma * t2
        rate = max(rate, q * ir[i])
    return out, rate


@njit(**J)
def xsph(v, off, nb, Wp, V, eps, kinds, slip):
    n = len(off) - 1
    out = np.empty((n, 3))
    for i in prange(n):
        a = b = c = 0.0
        for k in range(off[i], off[i + 1]):
            j = nb[k]
            w = Wp[k] * (1.0 - slip if slip > 0 and kinds[i] != kinds[j] else 1.0)
            a += (v[j, 0] - v[i, 0]) * w
            b += (v[j, 1] - v[i, 1]) * w
            c += (v[j, 2] - v[i, 2]) * w
        out[i, 0] = v[i, 0] + eps * V * a
        out[i, 1] = v[i, 1] + eps * V * b
        out[i, 2] = v[i, 2] + eps * V * c
    return out


@njit(**J)
def curl(v, off, nb, x, G, V, correct):
    """ vorticity. correct applies the kernel gradient correction (KGC) matrix """
    n = len(off) - 1
    out = np.empty((n, 3))
    for i in prange(n):
        L = np.zeros((3, 3))
        M = np.zeros((3, 3))
        for k in range(off[i], off[i + 1]):
            j = nb[k]
            for a in range(3):
                dv = v[j, a] - v[i, a]
                dx = x[j, a] - x[i, a]
                for b in range(3):
                    L[a, b] += V * dv * G[k, b]
                    M[a, b] += V * dx * G[k, b]
        if correct:
            det = (M[0, 0] * (M[1, 1] * M[2, 2] - M[1, 2] * M[2, 1]) - M[0, 1] * (M[1, 0] * M[2, 2] - M[1, 2] * M[2, 0])
                   + M[0, 2] * (M[1, 0] * M[2, 1] - M[1, 1] * M[2, 0]))
            if abs(det) > 0.1:
                I = np.empty((3, 3))
                for a in range(3):
                    for b in range(3):
                        a1, a2, b1, b2 = (a + 1) % 3, (a + 2) % 3, (b + 1) % 3, (b + 2) % 3
                        I[b, a] = (M[a1, b1] * M[a2, b2] - M[a1, b2] * M[a2, b1]) / det
                R = np.zeros((3, 3))
                for a in range(3):
                    for b in range(3):
                        for c in range(3):
                            R[a, b] += L[a, c] * I[c, b]
                L = R
        out[i, 0] = L[2, 1] - L[1, 2]
        out[i, 1] = L[0, 2] - L[2, 0]
        out[i, 2] = L[1, 0] - L[0, 1]
    return out


@njit(**J)
def confinement(w, off, nb, G, V, h, eps):
    """ vorticity confinement acceleration, eps * h * (N x w) """
    n = len(off) - 1
    mag = np.sqrt(w[:, 0] ** 2 + w[:, 1] ** 2 + w[:, 2] ** 2)
    out = np.zeros((n, 3))
    for i in prange(n):
        a = b = c = 0.0
        for k in range(off[i], off[i + 1]):
            d = V * (mag[nb[k]] - mag[i])
            a += d * G[k, 0]
            b += d * G[k, 1]
            c += d * G[k, 2]
        m = math.sqrt(a * a + b * b + c * c)
        if m > 1e-6:
            s = eps * h / m
            out[i, 0] = s * (b * w[i, 2] - c * w[i, 1])
            out[i, 1] = s * (c * w[i, 0] - a * w[i, 2])
            out[i, 2] = s * (a * w[i, 1] - b * w[i, 0])
    return out


@njit(**J)
def stretch(w, v, off, nb, G, V, dt):
    """ vorticity carried over one step, including vortex stretching """
    n = len(off) - 1
    out = np.empty((n, 3))
    for i in prange(n):
        a = b = c = 0.0
        for k in range(off[i], off[i + 1]):
            j = nb[k]
            d = V * (w[i, 0] * G[k, 0] + w[i, 1] * G[k, 1] + w[i, 2] * G[k, 2])
            a += (v[j, 0] - v[i, 0]) * d
            b += (v[j, 1] - v[i, 1]) * d
            c += (v[j, 2] - v[i, 2]) * d
        out[i, 0], out[i, 1], out[i, 2] = w[i, 0] + dt * a, w[i, 1] + dt * b, w[i, 2] + dt * c
    return out


@njit(**J)
def stream_velocity(dw, x, off, nb, G, V, spacing):
    """ velocity from lost vorticity through the stream function psi """
    n = len(off) - 1
    psi = np.empty((n, 3))
    for i in prange(n):
        a = b = c = 0.0
        for k in range(off[i], off[i + 1]):
            j = nb[k]
            r = math.sqrt((x[i, 0] - x[j, 0]) ** 2 + (x[i, 1] - x[j, 1]) ** 2 + (x[i, 2] - x[j, 2]) ** 2)
            f = V / (4 * math.pi * max(r, 0.5 * spacing))
            a += dw[j, 0] * f
            b += dw[j, 1] * f
            c += dw[j, 2] * f
        psi[i, 0], psi[i, 1], psi[i, 2] = a, b, c
    out = np.empty((n, 3))
    for i in prange(n):
        a = b = c = 0.0
        for k in range(off[i], off[i + 1]):
            j = nb[k]
            p0, p1, p2 = psi[j, 0] - psi[i, 0], psi[j, 1] - psi[i, 1], psi[j, 2] - psi[i, 2]
            a += V * (G[k, 1] * p2 - G[k, 2] * p1)
            b += V * (G[k, 2] * p0 - G[k, 0] * p2)
            c += V * (G[k, 0] * p1 - G[k, 1] * p0)
        out[i, 0], out[i, 1], out[i, 2] = a, b, c
    return out


@njit(**J)
def poisson_correction(err, x, off, nb, V, h, dt):
    """
        pressure over density from the Green's function of the Poisson equation.
        Near neighbours use a smoothed ball potential, far ones a point source
    """
    n = len(off) - 1
    out = np.empty(n)
    ball = (3.0 * V / (4.0 * math.pi)) ** (1.0 / 3.0)
    near = 0.5 * h
    for i in prange(n):
        s = err[i] * 0.5 * ball * ball
        for k in range(off[i], off[i + 1]):
            j = nb[k]
            r = math.sqrt((x[i, 0] - x[j, 0]) ** 2 + (x[i, 1] - x[j, 1]) ** 2 + (x[i, 2] - x[j, 2]) ** 2)
            q = V / (4.0 * math.pi)
            s += err[j] * (q / math.sqrt(r * r + 0.25 * ball * ball) if r < near else q / r)
        out[i] = s / (dt * dt)
    return out


@njit(**J)
def pbf_lambda(x, off, nb, h, kind, V, lam, gL, ir, soft, slack):
    n = len(off) - 1
    out = np.empty(n)
    w0 = W(0.0, h, kind)
    err = 0.0
    for i in prange(n):
        s = w0
        a, b, c, q = gL[i, 0], gL[i, 1], gL[i, 2], 0.0
        for k in range(off[i], off[i + 1]):
            j = nb[k]
            d0, d1, d2 = x[i, 0] - x[j, 0], x[i, 1] - x[j, 1], x[i, 2] - x[j, 2]
            r = math.sqrt(d0 * d0 + d1 * d1 + d2 * d2)
            s += W(r, h, kind)
            g = V * dW(r, h, kind) / r if r > 1e-9 else 0.0
            a += g * d0
            b += g * d1
            c += g * d2
            q += g * g * r * r * ir[j]
        C = max(V * s + lam[i] - 1.0 - slack[i], 0.0)
        err += C
        out[i] = -C / ((a * a + b * b + c * c) * ir[i] + q + soft * ir[i] / (h * h))
    return out, err / n


@njit(**J)
def pbf_shift(x, l, off, nb, h, kind, V, gL, ir, k_corr, limit):
    n = len(off) - 1
    out = np.empty((n, 3))
    wq = W(0.2 * h, h, kind)
    for i in prange(n):
        a, b, c = l[i] * gL[i, 0], l[i] * gL[i, 1], l[i] * gL[i, 2]
        for k in range(off[i], off[i + 1]):
            j = nb[k]
            d0, d1, d2 = x[i, 0] - x[j, 0], x[i, 1] - x[j, 1], x[i, 2] - x[j, 2]
            r = math.sqrt(d0 * d0 + d1 * d1 + d2 * d2)
            if r < 1e-9 or r >= h:
                continue
            sc = -k_corr * (W(r, h, kind) / wq) ** 4 * h * h * 0.5 * (1.0 / ir[i] + 1.0 / ir[j]) if k_corr > 0 else 0.0
            g = V * dW(r, h, kind) / r * (l[i] + l[j] + sc)
            a += g * d0
            b += g * d1
            c += g * d2
        a, b, c = a * ir[i], b * ir[i], c * ir[i]
        m = math.sqrt(a * a + b * b + c * c)
        f = limit / m if m > limit else 1.0
        out[i, 0], out[i, 1], out[i, 2] = a * f, b * f, c * f
    return out


@njit(**J)
def diffuse(T, x, off, nb, G, V, h, k):
    """ SPH Laplacian of a scalar times k. also returns the largest rate """
    n = len(off) - 1
    out = np.empty(n)
    rate = 0.0
    for i in prange(n):
        s = q = 0.0
        for m in range(off[i], off[i + 1]):
            j = nb[m]
            d0, d1, d2 = x[i, 0] - x[j, 0], x[i, 1] - x[j, 1], x[i, 2] - x[j, 2]
            f = -2.0 * k * V * (d0 * G[m, 0] + d1 * G[m, 1] + d2 * G[m, 2]) / (d0 * d0 + d1 * d1 + d2 * d2 + 0.01 * h * h)
            s += f * (T[j] - T[i])
            q += f
        out[i] = s
        rate = max(rate, q)
    return out, rate


@njit(**J)
def interface_terms(v, delta, x, off, nb, G, V, h, ir, kinds, cs, damp):
    """
        FSISPH extras. dd is the conservative density diffusion inside each
        material, a the dissipative pressure that stops materials interpenetrating
    """
    n = len(off) - 1
    dd = np.zeros(n)
    a = np.zeros((n, 3))
    for i in prange(n):
        for k in range(off[i], off[i + 1]):
            j = nb[k]
            d0, d1, d2 = x[i, 0] - x[j, 0], x[i, 1] - x[j, 1], x[i, 2] - x[j, 2]
            r2 = d0 * d0 + d1 * d1 + d2 * d2 + 0.01 * h * h
            xg = d0 * G[k, 0] + d1 * G[k, 1] + d2 * G[k, 2]
            if kinds[i] == kinds[j]:
                dd[i] += 2.0 * damp * h * cs * V * (delta[i] - delta[j]) * xg / r2
            else:
                vn = (v[i, 0] - v[j, 0]) * d0 + (v[i, 1] - v[j, 1]) * d1 + (v[i, 2] - v[j, 2]) * d2
                if vn < 0:
                    ps = -vn / math.sqrt(r2) * cs / (ir[i] + ir[j]) * ir[i] * V
                    a[i, 0] -= ps * G[k, 0]
                    a[i, 1] -= ps * G[k, 1]
                    a[i, 2] -= ps * G[k, 2]
    return dd, a


@njit(cache=True, inline="always")
def _spread(x, G, V, h, sigma, i, j, k):
    """ diffusive exchange rate of a pair """
    d0, d1, d2 = x[i, 0] - x[j, 0], x[i, 1] - x[j, 1], x[i, 2] - x[j, 2]
    return -2.0 * sigma * V * (d0 * G[k, 0] + d1 * G[k, 1] + d2 * G[k, 2]) / (d0 * d0 + d1 * d1 + d2 * d2 + 0.01 * h * h)


@njit(cache=True, inline="always")
def _exchange(alpha, drift, G, V, i, j, k, spread, out):
    """
        volume of every fluid that leaves i for j per unit time. What the drift
        carries one way comes back as the mixture found there, so that particles
        keep their volume. Swapping i and j gives exactly the opposite
    """
    K, net = alpha.shape[1], 0.0
    for p in range(K):
        # G points from i to j. Upwinded: each side sends what it holds
        ui = drift[i, p, 0] * G[k, 0] + drift[i, p, 1] * G[k, 1] + drift[i, p, 2] * G[k, 2]
        uj = drift[j, p, 0] * G[k, 0] + drift[j, p, 1] * G[k, 1] + drift[j, p, 2] * G[k, 2]
        out[p] = V * (max(ui, 0.0) * alpha[i, p] + min(uj, 0.0) * alpha[j, p])
        net += out[p]
    for p in range(K):
        out[p] += spread * (alpha[i, p] - alpha[j, p]) - net * (alpha[j, p] if net > 0 else alpha[i, p])


@njit(**J)
def mixture(alpha, a_rel, rho, off, nb, x, G, V, h, tau, sigma, dt, vmax):
    """
        advance volume fractions of the mixture model. Drift velocity follows
        gravity (heavy fluids sink through light ones) plus Brownian diffusion.
        Conserves the volume of every fluid. also returns the largest diffusion rate
    """
    n, K = alpha.shape
    drift = np.zeros((n, K, 3))
    for i in prange(n):
        rm = 0.0
        for p in range(K):
            rm += alpha[i, p] * rho[p]
        mean = 0.0
        for p in range(K):
            mean += alpha[i, p] * rho[p] / rm * rho[p]
        for p in range(K):
            f = tau * (rho[p] - mean) / rm
            m = 0.0
            for c in range(3):
                drift[i, p, c] = f * a_rel[i, c]
                m += drift[i, p, c] ** 2
            m = math.sqrt(m)
            if m > vmax:
                for c in range(3):
                    drift[i, p, c] *= vmax / m
    # the share of its exchange that a particle can afford without running out of a fluid
    afford = np.ones(n)
    rate = 0.0
    for i in prange(n):
        flux, leaving, q = np.empty(K), np.zeros(K), 0.0
        for k in range(off[i], off[i + 1]):
            spread = _spread(x, G, V, h, sigma, i, nb[k], k)
            q += spread
            _exchange(alpha, drift, G, V, i, nb[k], k, spread, flux)
            for p in range(K):
                leaving[p] += max(flux[p], 0.0)
        for p in range(K):
            if dt * leaving[p] > alpha[i, p]:
                afford[i] = min(afford[i], alpha[i, p] / (dt * leaving[p]))
        rate = max(rate, q)
    out = np.empty((n, K))
    for i in prange(n):
        flux, total = np.empty(K), np.zeros(K)
        for k in range(off[i], off[i + 1]):
            j = nb[k]
            _exchange(alpha, drift, G, V, i, j, k, _spread(x, G, V, h, sigma, i, j, k), flux)
            share = min(afford[i], afford[j])
            for p in range(K):
                total[p] += share * flux[p]
        for p in range(K):
            out[i, p] = max(alpha[i, p] - dt * total[p], 0.0)
    return out, rate
