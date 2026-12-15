"""Continuum two-ion slab MMS, differentiated in normalised physical coordinates.

No numerical operator or finest-grid solution enters the reference or sources.
The orthogonal slab exercises particle, momentum and total-energy
transport, parallel electrical work and conservative polarisation transport.
Forcing is derived from continuum equations, never from discrete operators.
"""

from functools import cache

import numpy as np
import sympy as s

EVOLVED = ("Ni", "Nj", "NVi", "NVj", "Pe", "Vort", "Eion", "NVe")
RECOVERED = ("Pi", "pi", "pj", "Tion", "phi", "psi", "chi")

X, Y, Z, t = s.symbols("X Y Z t", real=True)
COORDINATES = (X, Y, Z, t)
LENGTH = s.Integer(10)


def grad(f):
    return s.Matrix([s.diff(f, X), s.diff(f, Z)])


def div(v):
    return s.diff(v[0], X) + s.diff(v[1], Z)


def metric():
    return s.eye(2)


def lap(f, H=None):
    return div((s.eye(2) if H is None else H) * grad(f))


def drift(f):
    return s.Matrix([s.diff(f, Z), -s.diff(f, X)])


def advection(q, f):
    return grad(q).dot(drift(f))


def common_temperature(psi, ni, nj):
    return 2 * psi / (2 * ni + s.Rational(3, 2) * nj)


def pressure_shape(a):
    return 1 - s.cos(2 * a)


@cache
def model():
    """Return a smooth slab solution and independently differentiated forcing."""
    r = s.Rational
    k = 2 * s.pi / LENGTH
    a, b, d = s.pi * X / LENGTH, k * Y, k * Z
    phase = b - t / 5
    ni = (
        1
        + r(1, 20) * s.cos(2 * a) * s.cos(phase)
        + r(3, 100) * s.sin(a) ** 2 * s.cos(d)
    )
    nj = r(1, 4) * (
        1 + r(1, 20) * s.sin(a) ** 2 * s.cos(2 * a) * s.sin(phase) * s.cos(d)
    )
    vi = r(1, 10) + r(1, 50) * s.sin(a) ** 2 * s.sin(b + t / 5) * s.cos(d)
    vj = r(7, 100) + r(3, 200) * s.sin(a) ** 2 * s.cos(phase) * s.sin(d)
    phi = r(1, 10) * s.sin(a) * s.cos(d) * s.cos(phase)
    psi = s.Integer(1)
    ti = common_temperature(psi, ni, nj)
    pi, pj = ni * ti, nj * ti
    ne = ni + 2 * nj
    pe = 3 + r(1, 50) * s.cos(2 * a) * s.cos(d) * s.sin(phase) - pi - pj
    mi, mj = 2 * ni * vi, 3 * nj * vj
    ki, kj = ni * vi**2, r(3, 2) * nj * vj**2
    rho, pressure, Phi, c = 2 * ni + 3 * nj, pi + pj, phi + psi, s.Integer(2)
    omega = c * lap(Phi)
    kperp = c * grad(Phi).dot(grad(Phi)) / 2
    energy = r(3, 2) * pressure + ki + kj + kperp
    reynolds = -c * s.Matrix([advection(q, phi) for q in grad(Phi)])
    # Phi is a perpendicular Laplacian eigenfunction, so div(Reynolds)=0.
    # Chi has Neumann radial guards and zero Z mean. Its current is obtained
    # by analytically integrating 2*lap(chi) in Y.
    chi = r(1, 50) * s.cos(2 * a) * s.cos(d) * s.sin(phase)
    parallel_current = r(2, 25) * k * s.cos(2 * a) * s.cos(d) * s.cos(phase)
    je = parallel_current - ni * vi - 2 * nj * vj
    ve = -je / ne
    jpol = -c * grad(chi) + reynolds
    terms = {"Vort.parallel_current": s.diff(parallel_current, Y)}
    rhs = {"Vort": terms["Vort.parallel_current"] + div(reynolds)}

    def polarisation(weight):
        return -div(weight * jpol)

    for name, n, v, m, p, mass, charge in (
        ("i", ni, vi, mi, pi, 2, 1),
        ("j", nj, vj, mj, pj, 3, 2),
    ):
        w = mass / (charge * rho)
        terms.update(
            {
                f"N{name}.exb": -advection(n, phi),
                f"N{name}.parallel": -s.diff(n * v, Y),
                f"N{name}.polarisation": polarisation(w * n),
                f"NV{name}.exb": -advection(m, phi),
                f"NV{name}.parallel": -s.diff(m * v, Y),
                f"NV{name}.pressure": -s.diff(p, Y),
                f"NV{name}.electric": -charge * n * s.diff(phi, Y),
                f"NV{name}.polarisation": polarisation(w * m),
            }
        )
        for variable in (f"N{name}", f"NV{name}"):
            rhs[variable] = sum(
                v for key, v in terms.items() if key.startswith(variable + ".")
            )
    me = -je / 1836
    terms.update(
        {
            "Pe.exb": -advection(pe, phi),
            "Pe.parallel": -s.diff(pe * ve, Y),
            "Pe.compression": -r(2, 3) * pe * s.diff(ve, Y),
            "Eion.exb": -advection(r(3, 2) * pressure + ki + kj, phi),
            "Eion.reynolds": -advection(kperp, phi),
            "Eion.parallel_electric": -s.diff(phi * (ni * vi + 2 * nj * vj), Y),
            "Eion.parallel": -s.diff(
                (r(5, 2) * pi + ki) * vi + (r(5, 2) * pj + kj) * vj, Y
            ),
            "Eion.polarisation": polarisation(
                Phi
                + 2 / rho * (r(3, 2) * pi + ki)
                + r(3, 2) / rho * (r(3, 2) * pj + kj)
            ),
            "Eion.electron_work": -phi * s.diff(je, Y),
            "NVe.exb": -advection(me, phi),
            "NVe.parallel": -s.diff(me * ve, Y),
            "NVe.pressure": -s.diff(pe, Y),
            "NVe.electric": ne * s.diff(phi, Y),
        }
    )
    for variable in ("Pe", "Eion", "NVe"):
        rhs[variable] = sum(
            v for key, v in terms.items() if key.startswith(variable + ".")
        )
    fields = dict(zip(EVOLVED, (ni, nj, mi, mj, pe, omega, energy, me)))
    fields.update(
        Pi=pressure,
        pi=pi,
        pj=pj,
        Tion=ti,
        phi=phi,
        psi=psi,
        chi=chi,
        Te=pe / ne,
        Ve=ve,
        Jpar=parallel_current,
        DivJpar=s.diff(parallel_current, Y),
    )
    sources = {name: s.diff(fields[name], t) - rhs[name] for name in EVOLVED}
    return fields, rhs, sources, terms


@cache
def evaluator(name):
    return s.lambdify(COORDINATES, model()[0][name], "numpy", cse=True)


def evaluate(name, x, y, z, time):
    """Evaluate on broadcastable physical coordinates, including guards."""
    result = evaluator(name)(x, y, z, time)
    return np.broadcast_to(
        result,
        np.broadcast_shapes(np.shape(x), np.shape(y), np.shape(z), np.shape(time)),
    )


def zero(expression):
    """Resolve finite trigonometric identities using independent differentiation."""
    return s.trigsimp(s.cancel(expression)) == 0


def preflight():
    """Verify recovery, current continuity and coverage before generating inputs."""
    fields, rhs, sources, terms = model()
    Phi = fields["phi"] + fields["psi"]
    assert zero(fields["Vort"] - 2 * lap(Phi))
    reynolds = -2 * s.Matrix([advection(q, fields["phi"]) for q in grad(Phi)])
    assert zero(div(reynolds))
    assert zero(2 * lap(fields["chi"]) - fields["DivJpar"] - div(reynolds))
    assert zero(s.diff(fields["Vort"], t) - rhs["Vort"] - sources["Vort"])
    current = fields["NVi"] / 2 + 2 * fields["NVj"] / 3 - 1836 * fields["NVe"]
    assert zero(current - fields["Jpar"])
    assert zero(s.diff(current, Y) - fields["DivJpar"])
    magnitudes = {
        key: abs(
            float(
                s.lambdify(COORDINATES, value, "numpy", cse=True)(
                    1.37, 2.91, 4.23, 0.73
                )
            )
        )
        for key, value in terms.items()
    }
    assert all(np.isfinite(value) and value > 1e-12 for value in magnitudes.values())
    assert set(EVOLVED) == sources.keys()
    assert zero(
        fields["Eion"]
        - s.Rational(3, 2) * fields["Pi"]
        - fields["NVi"] ** 2 / (4 * fields["Ni"])
        - fields["NVj"] ** 2 / (6 * fields["Nj"])
        - grad(Phi).dot(grad(Phi))
    )
    return {"continuum_identities": True, "sample_term_magnitudes": magnitudes}
