"""Register optical orders and identify periodic phase-transfer errors."""

import numpy as np


def partner(a, b):
    from contact import heaters

    # A rough mean-coefficient prediction only for locating the displaced beat.
    inp = heaters(67)
    rough = np.zeros((67, 67))
    reference = []
    for src in inp:
        x = rough.copy()
        for _ in range(12):
            near = sum(np.roll(x, v, axis=j) for v in [-1, 1] for j in [0, 1])
            x = (
                src
                + 0.21 * rough
                + 0.075 * near
                + 0.14 * (0.25 * x + 0.75 * 4.4)
                - 0.011 * x * x
            ) / 1.775
        reference.append(1.98 * (0.89 * x + 0.12))
        rough = x
    count = len(inp)
    init = np.array(reference)
    baseline = a.reshape(-1, 67, 67)
    ref = baseline.copy()
    ref[:count] *= np.exp(1j * init)
    obs = np.fft.fft2(b.reshape(-1, 67, 67))

    def register_orders(templates):
        result = []
        source = []
        peaks = []
        for f in np.fft.fft2(templates):
            corr = abs(np.fft.ifft2(obs * f.conj()))
            i, y, x = np.unravel_index(corr.argmax(), corr.shape)
            source.append(i)
            result.append(np.roll(b[i].reshape(67, 67), (-y, -x), axis=(0, 1)))
            peaks.append([corr.max(), np.partition(corr.ravel(), -2)[-2]])
        print(
            "mate margin",
            np.min(peaks, axis=0)[0] / 4489,
            np.max(peaks, axis=0)[1] / 4489,
        )
        return np.array(result), source

    trial, ids = register_orders(ref)
    if len(set(ids)) != len(a):
        # A broad drive distribution can wash out the mean complex beat.
        # Estimate a site-dependent linear phase response from heater pairs.
        assert len(set(ids[:count])) == count
        angles = init + np.angle(trial[:count] * ref[:count].conj())
        centered = inp - inp.mean(0)
        slope = (centered * (angles - angles.mean(0))).sum(0) / (centered**2).sum(0)
        center = angles.mean(0) + (3.25 - inp.mean(0)) * slope
        # Mean phasor for a uniform drive from zero to twice nominal.
        mu = np.exp(1j * center) * np.sinc(3.25 * slope / np.pi)
        ref[count:] *= mu / np.sqrt(np.mean(abs(mu) ** 2))
        trial, ids = register_orders(ref)
        print("Used heater-weighted beat registration")
    assert len(set(ids)) == len(a)
    return trial.reshape(a.shape)


def table(delta, z):
    N = 16384

    def hist(u, v):
        n = np.rint(N * u / (2 * np.pi)).astype(int) % N
        return np.bincount(n, v.real, minlength=N) + 1j * np.bincount(
            n, v.imag, minlength=N
        )

    return np.array([hist(u, v) for u, v in zip(delta, z)])


def harmonic(w):
    phase = np.arange(1, 10) * w[..., None]
    return np.concatenate([np.sin(phase), np.cos(phase)], axis=-1)


def law(delta, z):
    # Register the eight broad calibration pulses to the first one.
    u, v = delta[:8], z[:8]
    maps = table(u, v)
    orders = np.arange(-114, 115)
    corr = abs(np.fft.fft(maps * maps[0].conj(), axis=1)[:, orders * 4])
    shift = orders[corr.argmax(1)]
    print("relative modes", shift)
    residual = v * np.exp(-4j * (shift[:, None] + 195) * u)
    w = u.ravel()
    sequence = w.argsort()
    x = w[sequence]
    phase = np.unwrap(np.angle(residual.ravel()[sequence])) / 4
    fit = np.column_stack([x, np.ones(len(x)), harmonic(x)])
    coeff = np.linalg.lstsq(fit, phase, rcond=None)[0]
    print("initial order", coeff[0] + 195, "ripple", coeff[2:])
    return shift + int(np.rint(coeff[0])) + 195, coeff[2:]


def lift(data):
    n = len(data) // 2
    a, b = data.reshape(2, n, -1)
    b = partner(a, b)
    delta = np.angle(b * a.conj())
    z = a**4 * np.exp(-1j * delta)
    cal, co = law(delta, z)
    design = harmonic(delta)
    modes = np.arange(138, 252)
    echoes = np.arange(13, 28)
    cleaned = z * np.exp(-4j * (design @ co))
    gains = np.zeros(n)
    gains[:8] = cal
    lag = np.zeros(n)
    pos = np.zeros((n, 2), int)
    peaks = []
    for i in range(8, n):
        left = cleaned[i] * np.exp(-4j * modes[:, None] * delta[i])
        right = np.exp(4j * echoes[:, None] * delta[i - 1]).reshape(-1, 67, 67)
        if i < 10:
            F = np.fft.fft2(left.reshape(-1, 67, 67))
            G = np.fft.fft2(right)
            best = []
            for g in G:
                corr = np.fft.ifft2(F * g.conj()).real
                k, y, x = np.unravel_index(corr.argmax(), corr.shape)
                best.append((corr.max(), y, x))
            _, y, x = max(best)
            pos[i] = y, x
        else:
            pos[i] = (2 * pos[i - 1] - pos[i - 2]) % 67
        values = np.roll(right, tuple(pos[i]), axis=(1, 2)).reshape(len(echoes), -1)
        corr = (left @ values.T.conj()).real
        k, j = np.unravel_index(corr.argmax(), corr.shape)
        gains[i], lag[i] = modes[k], echoes[j]
        peaks.append([corr.max(), np.partition(corr.ravel(), -2)[-2]])
    print(
        "echo carrier margin",
        np.min(peaks, axis=0)[0] / 4489,
        np.max(peaks, axis=0)[1] / 4489,
    )
    print("initial echo offsets", pos[8:10])
    q = gains[:, None] + 0.25

    def echo(v):
        return lag[:, None] * np.array(
            [
                np.roll(z.reshape(67, 67), tuple(d), axis=(0, 1))
                for z, d in zip(np.roll(v, 1, axis=0), pos)
            ]
        ).reshape(n, -1)

    observed = np.angle(a)
    signal = observed - q * delta - echo(delta)
    for _ in range(3):
        residual = 0.25 * np.angle(np.exp(4j * (signal - design @ co)))
        co += np.linalg.lstsq(design.reshape(-1, 18), residual.ravel(), rcond=None)[0]
    period = np.rint((signal - design @ co) * 2 / np.pi) % 4
    u = (delta + 2 * np.pi * period + 0.2) % (8 * np.pi) - 0.2
    u += residual / q
    print("order residuals", abs(residual).max(), np.std(residual), u.min(), u.max())
    for _ in range(7):
        model = q * u + echo(u) + harmonic(u) @ co
        u += np.angle(np.exp(1j * (observed - model))) / q
    return u.reshape(n, 67, 67) / 1.98
