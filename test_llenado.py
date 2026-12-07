"""Pruebas del llenado y rebalse en relieves sintéticos con respuesta conocida.

    python -m pytest test_llenado.py      (o: python test_llenado.py)
"""

import numpy as np

from llenado import llenar

A = 25.0   # m² por celda


def _dos_pozos(muro=100.0, fondo_izq=0.0, fondo_der=1.0):
    """Dos pozos parabólicos separados por un collado de cota 5 m. Borde = muro alto."""
    H, W = 41, 81
    y, x = np.mgrid[0:H, 0:W].astype(float)
    zi = fondo_izq + 0.02 * ((x - 20) ** 2 + (y - 20) ** 2)
    zd = fondo_der + 0.02 * ((x - 60) ** 2 + (y - 20) ** 2)
    z = np.where(x < 40, zi, zd)
    z[:, 40] = 50.0                            # divisoria
    z[20, 30:51] = np.minimum(z[20, 30:51], 5.0)   # canal plano: collado en 5 m
    z[0, :] = z[-1, :] = z[:, 0] = z[:, -1] = muro
    return z


def _vol(prof):
    return float(np.nansum(prof) * A)


def _lago_plano(z, prof):
    sup = (z + prof)[prof > 1e-9]
    return sup.max() - sup.min()


def test_cada_pozo_guarda_su_lluvia():
    z = _dos_pozos()
    P = 0.002                                   # 2 mm: no rebalsa nada
    prof, info, _ = llenar(z, P, A)
    izq, der = prof[:, :40], prof[:, 41:]
    # lluvia que cae en cada cuenca (sin el muro, que escurre afuera)
    interior = np.zeros_like(z, bool); interior[1:-1, 1:-1] = True
    lluvia_izq = P * A * interior[:, :40].sum()
    lluvia_der = P * A * interior[:, 41:].sum()
    # el canal y sus orillas (3 filas x 21 columnas) pueden escurrir a cualquiera de
    # los dos lados: esa lluvia es la tolerancia
    tol = P * A * 3 * 21
    assert abs(_vol(izq) - lluvia_izq) < tol
    assert abs(_vol(der) - lluvia_der) < tol
    assert _lago_plano(z[:, :40], izq) < 1e-9
    # todo lo que cayó adentro (fuera del muro) quedó guardado
    assert abs(info["guardada_m3"] - P * A * interior.sum()) < 1e-9


def test_rebalse_al_vecino():
    # izquierdo playo (fondo 3 m), derecho hondo (fondo 0 m): con esta lluvia el
    # izquierdo rebalsa por el collado de 5 m y el derecho recibe el excedente
    z = _dos_pozos(fondo_izq=3.0, fondo_der=0.0)
    zi, zd = z[1:-1, 1:40], z[1:-1, 41:-1]   # incluye el canal (cota 5: no guarda)
    cap_izq = A * np.clip(5.0 - zi, 0, None).sum()
    cap_der = A * np.clip(5.0 - zd, 0, None).sum()
    P = 1.1 * cap_izq / (A * zi.size)
    assert P * A * (zi.size + zd.size + 39) < cap_izq + cap_der   # precondición del caso
    prof, info, _ = llenar(z, P, A)
    nivel_izq = (z + prof)[20, 20]
    assert abs(nivel_izq - 5.0) < 1e-6, nivel_izq     # lleno justo hasta el collado
    nivel_der = (z + prof)[20, 60]
    assert nivel_der < 5.0                            # el otro todavía no
    # conservación: todo lo que cayó adentro quedó guardado
    lluvia_adentro = P * A * (z.shape[0] - 2) * (z.shape[1] - 2)
    assert abs(_vol(prof) - lluvia_adentro) / lluvia_adentro < 1e-9


def test_un_solo_lago_y_conservacion():
    z = _dos_pozos()
    P = 4.0                                            # mucha agua: un solo lago > 5 m
    prof, info, _ = llenar(z, P, A)
    assert _lago_plano(z, prof) < 1e-9
    nivel = (z + prof)[20, 20]
    assert 5.0 < nivel < 100.0
    lluvia_adentro = P * A * (z.shape[0] - 2) * (z.shape[1] - 2)
    assert abs(_vol(prof) - lluvia_adentro) / lluvia_adentro < 1e-9


def test_salida_al_borde():
    """Con un muro bajo, el lago no puede pasar su cota: el resto sale."""
    z = _dos_pozos(muro=100.0)
    z[20, 0] = 6.0                                     # salida al borde en 6 m
    z[20, 1:20] = np.minimum(z[20, 1:20], 6.0)
    prof, info, _ = llenar(z, 10.0, A)
    nivel = np.nanmax((z + prof)[prof > 0])
    assert abs(nivel - 6.0) < 1e-6
    assert info["sale_m3"] > 0
    assert abs(info["guardada_m3"] + info["sale_m3"] - info["lluvia_total_m3"]) < 1e-6


def test_relieve_aleatorio_invariantes_fisicos():
    """Relieve rugoso al azar, varias lluvias. Invariantes que tiene que cumplir el
    agua quieta:
      - cada lago (componente conexa mojada) tiene superficie horizontal;
      - ninguna celda seca vecina de un lago está por debajo de su superficie
        (si no, el agua seguiría corriendo);
      - lluvia = guardada + sale."""
    from scipy import ndimage
    rng = np.random.default_rng(0)
    z = ndimage.gaussian_filter(rng.normal(size=(150, 150)), 4) * 40
    z[:3, :] = np.nan                                  # costa: salida
    for P in (0.01, 0.1, 0.5):
        prof, info, _ = llenar(z, P, A)
        assert abs(info["guardada_m3"] + info["sale_m3"] - info["lluvia_total_m3"]) < 1e-6
        mojado = prof > 1e-9
        lagos, n = ndimage.label(mojado, structure=np.ones((3, 3)))
        sup = z + prof
        for k in range(1, n + 1):
            m = lagos == k
            s = sup[m]
            assert s.max() - s.min() < 1e-6, (P, k, s.max() - s.min())
            borde = ndimage.binary_dilation(m, structure=np.ones((3, 3))) & ~m & np.isfinite(z)
            assert (z[borde] >= s.max() - 1e-6).all(), (P, k)


if __name__ == "__main__":
    for nombre, f in list(globals().items()):
        if nombre.startswith("test_"):
            f(); print("ok", nombre)
