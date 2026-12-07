"""
Llenado y rebalse de pozos (Fill-Spill-Merge) sobre un relieve en grilla.

Para una lluvia uniforme de P mm caída de golpe, calcula dónde queda quieta el agua
si nada se infiltra ni se va por los desagües. Es el estado final estático: no hay
tiempos, y por eso es una cota superior de dónde se junta el agua.

Física/algoritmo (inspirado en Barnes, Callaghan y Wickert 2020, "Computing
water flow through complex landscapes, Part 3: Fill-Spill-Merge"):

  1. Cuencas de los pozos. Cada celda escurre a su vecina de mayor pendiente (D8)
     hasta llegar a un mínimo local (un pozo) o salir del dominio ("afuera": el río,
     el Riachuelo o la Provincia). Cada pozo define una cuenca; la lluvia que cae
     en ella termina en ese pozo.
  2. Collados. Entre dos cuencas vecinas, el agua pasa por el punto más bajo de la
     divisoria: el collado, de cota max(z_a, z_b) minimizada sobre el borde común.
  3. Jerarquía. Ordenando los collados de menor a mayor y uniendo cuencas (Kruskal),
     se arma un árbol: cada nodo interno es "estos dos pozos se vuelven uno cuando el
     agua supera la cota s". "Afuera" es una hoja de capacidad infinita.
  4. Reparto. Cada nodo tiene capacidad V(s_arriba): el volumen que entra antes de
     rebalsar por el collado de su padre. De arriba hacia abajo:
       - si el agua de un nodo alcanza para llenar sus dos hijos hasta el collado
         que los separa, forman un único lago de nivel h, con V(h) = agua;
       - si no, el hijo que se pasa de su capacidad rebalsa el excedente al otro
         hijo, que lo recibe en la cuenca vecina al collado. Lo que rebalsa hacia
         "afuera" se pierde.
     V(h) = A_celda * sum_{z_i < h} (h - z_i), calculado exactamente con las
     elevaciones ordenadas de cada cuenca.

El volumen se conserva exactamente: lluvia = agua guardada + agua que sale.
"""

import numpy as np

AFUERA = 0          # id de la hoja "afuera"

# vecinos D8: (dy, dx, distancia relativa)
VECINOS = [(-1, -1, np.sqrt(2)), (-1, 0, 1.0), (-1, 1, np.sqrt(2)), (0, -1, 1.0),
           (0, 1, 1.0), (1, -1, np.sqrt(2)), (1, 0, 1.0), (1, 1, np.sqrt(2))]


def _desplazar(a, dy, dx, relleno):
    """b[i, j] = a[i + dy, j + dx], con relleno fuera de la grilla."""
    b = np.full_like(a, relleno)
    H, W = a.shape
    ys, yd = (slice(dy, H), slice(0, H - dy)) if dy >= 0 else (slice(0, H + dy), slice(-dy, H))
    xs, xd = (slice(dx, W), slice(0, W - dx)) if dx >= 0 else (slice(0, W + dx), slice(-dx, W))
    b[yd, xd] = a[ys, xs]
    return b


def cuencas(z):
    """Etiqueta de cuenca (hoja) de cada celda. 0 = escurre afuera, -1 = sin dato.
    Devuelve (etiqueta, n_hojas incluyendo afuera)."""
    H, W = z.shape
    valido = np.isfinite(z)
    n = H * W
    idx = np.arange(n, dtype=np.int64).reshape(H, W)
    mejor = np.zeros((H, W), np.float64)          # pendiente máxima
    receptor = idx.copy()                          # por defecto: ella misma (pozo)
    SALIDA = n                                     # nodo virtual "afuera"
    zf = np.where(valido, z, np.nan)
    for dy, dx, d in VECINOS:
        zn = _desplazar(zf, dy, dx, np.nan)
        afuera_nb = ~np.isfinite(zn)
        pend = np.where(afuera_nb, np.inf, (zf - zn) / d)   # vecino sin dato = salida
        m = valido & (pend > mejor)
        mejor[m] = pend[m]
        rn = _desplazar(idx, dy, dx, -1)
        receptor[m] = np.where(afuera_nb[m], SALIDA, rn[m])
    receptor[~valido] = SALIDA

    # cada celda -> su pozo terminal (saltos de puntero)
    p = np.append(receptor.ravel(), SALIDA)
    while True:
        q = p[p]
        if np.array_equal(q, p):
            break
        p = q
    terminal = p[:n]

    # Celdas sin vecino más bajo = pozos. Dos pozos vecinos tienen la misma cota (cada
    # uno no es más alto que el otro), así que una zona plana es un único pozo.
    from scipy import ndimage
    es_pozo = (receptor == idx) & valido
    grupo, n_pozos = ndimage.label(es_pozo, structure=np.ones((3, 3)))
    hoja_de = np.zeros(n + 1, np.int64)
    hoja_de[:n] = grupo.ravel()
    hoja_de[SALIDA] = AFUERA
    et = hoja_de[terminal].reshape(H, W)
    et[~valido] = -1
    return et, n_pozos + 1


def collados(z, et):
    """Aristas (hoja_a, hoja_b, cota del collado), una por par de cuencas vecinas."""
    a_l, b_l, w_l = [], [], []
    for dy, dx in ((0, 1), (1, 0), (1, 1), (1, -1)):
        en = _desplazar(et, dy, dx, -1)
        zn = _desplazar(z, dy, dx, np.nan)
        m = (et >= 0) & (en >= 0) & (et != en)
        a, b = et[m], en[m]
        w = np.maximum(z[m], zn[m])
        a_l.append(np.minimum(a, b)); b_l.append(np.maximum(a, b)); w_l.append(w)
    a = np.concatenate(a_l); b = np.concatenate(b_l); w = np.concatenate(w_l)
    o = np.lexsort((w, b, a))
    a, b, w = a[o], b[o], w[o]
    primero = np.ones(len(a), bool)
    primero[1:] = (a[1:] != a[:-1]) | (b[1:] != b[:-1])
    return a[primero], b[primero], w[primero]


class Arbol:
    """Jerarquía de depresiones construida con Kruskal sobre los collados."""

    def __init__(self, n_hojas, a, b, w):
        L = n_hojas
        tot = 2 * L
        self.L = L
        self.hijo = np.full((tot, 2), -1, np.int64)
        self.entrada = np.full((tot, 2), -1, np.int64)   # hoja por la que entra el agua a cada hijo
        self.collado = np.full(tot, np.inf)               # cota a la que se unen los hijos
        self.padre = np.full(tot, -1, np.int64)
        self.afuera = np.zeros(tot, bool)
        self.afuera[AFUERA] = True

        uf = np.arange(tot)

        def raiz(x):
            r = x
            while uf[r] != r:
                r = uf[r]
            while uf[x] != r:
                uf[x], x = r, uf[x]
            return r

        sig = L
        for k in np.argsort(w, kind="stable"):
            ra, rb = raiz(a[k]), raiz(b[k])
            if ra == rb:
                continue
            N = sig; sig += 1
            self.hijo[N] = (ra, rb)
            self.entrada[N] = (a[k], b[k])
            self.collado[N] = w[k]
            self.padre[ra] = self.padre[rb] = N
            self.afuera[N] = self.afuera[ra] | self.afuera[rb]
            uf[ra] = uf[rb] = N
        self.n = sig
        self.raices = np.flatnonzero(self.padre[:sig] == -1)
        # cota a la que el nodo rebalsa hacia su hermano/padre
        self.s_arriba = np.full(sig, np.inf)
        tiene = self.padre[:sig] >= 0
        self.s_arriba[tiene] = self.collado[self.padre[:sig][tiene]]
        self._euler()

    def _euler(self):
        """Orden DFS: las hojas de cada subárbol quedan contiguas en self.orden_hojas."""
        n = self.n
        self.ini = np.zeros(n, np.int64); self.fin = np.zeros(n, np.int64)
        orden = []
        for r in self.raices:
            pila = [(r, False)]
            while pila:
                x, cerrado = pila.pop()
                if cerrado:
                    self.fin[x] = len(orden)
                    continue
                self.ini[x] = len(orden)
                if x < self.L:
                    orden.append(x)
                    self.fin[x] = len(orden)
                else:
                    pila.append((x, True))
                    pila.append((self.hijo[x, 1], False))
                    pila.append((self.hijo[x, 0], False))
        self.orden_hojas = np.array(orden, np.int64)
        self.pos_hoja = np.empty(self.L, np.int64)
        self.pos_hoja[self.orden_hojas] = np.arange(self.L)

    def contiene(self, x, hoja):
        p = self.pos_hoja[hoja]
        return (self.ini[x] <= p) & (p < self.fin[x])


class Almacenamiento:
    """V_hoja(h) = A * sum_{z_i < h} (h - z_i), exacto, vectorizado."""

    def __init__(self, z, et, n_hojas, area):
        m = et > 0
        zz, ee = z[m].astype(np.float64), et[m].astype(np.int64)
        o = np.lexsort((zz, ee))
        self.z = zz[o]; self.e = ee[o]
        self.cum = np.concatenate([[0.0], np.cumsum(self.z)])
        self.inicio = np.searchsorted(self.e, np.arange(n_hojas + 1))
        self.area = area
        self.zmin, self.zmax = float(self.z.min()), float(self.z.max())
        self.n_celdas = np.diff(self.inicio)

    def _clave(self, e, h):
        # orden lexicográfico (hoja, z) como un único float
        return e * 1e3 + (np.clip(h, self.zmin - 1, self.zmax + 1) - self.zmin + 1)

    def volumen(self, hojas, h):
        hojas = np.asarray(hojas, np.int64); h = np.asarray(h, np.float64)
        claves = self.e * 1e3 + (self.z - self.zmin + 1)
        pos = np.searchsorted(claves, self._clave(hojas, h), side="left")
        k = pos - self.inicio[hojas]
        s = self.cum[pos] - self.cum[self.inicio[hojas]]
        v = self.area * (k * np.minimum(h, self.zmax + 1e6) - s)
        return np.where(np.isinf(h), np.inf, v)

    def nivel_hojas(self, hojas, agua, techo):
        """Como nivel(), vectorizado para muchos lagos de una sola hoja cada uno."""
        a0 = self.inicio[hojas]
        m = self.inicio[hojas + 1] - a0                   # celdas de cada hoja
        w = agua / self.area

        def vb(j):                                       # volumen/area con j celdas bajo el agua
            i = a0 + j - 1
            return self.z[i] * j - (self.cum[i + 1] - self.cum[a0])

        # j = cantidad de celdas con Vb <= agua (búsqueda binaria vectorizada)
        lo = np.ones_like(m)                             # Vb(1) = 0 <= agua siempre
        hi = m.copy()
        while True:
            act = lo < hi
            if not act.any():
                break
            mid = (lo + hi + 1) // 2
            ok = act & (vb(np.where(act, mid, 1)) <= w)
            lo = np.where(ok, mid, lo)
            hi = np.where(act & ~ok, mid - 1, hi)
        j = lo
        h = (w + self.cum[a0 + j] - self.cum[a0]) / j
        return np.minimum(h, techo)

    def nivel(self, hojas, agua, techo):
        """Nivel h tal que sum_hojas V(h) = agua, para un conjunto de hojas (un lago)."""
        segs = [np.arange(self.inicio[x], self.inicio[x + 1]) for x in hojas]
        zs = np.sort(self.z[np.concatenate(segs)]) if segs else np.array([])
        if agua <= 0 or len(zs) == 0:
            return np.nan
        S = np.concatenate([[0.0], np.cumsum(zs)])
        j = np.arange(1, len(zs) + 1)
        Vb = self.area * (zs * j - S[1:])          # volumen con el nivel en zs[j-1]
        jj = max(int(np.searchsorted(Vb, agua, side="right")), 1)
        h = (agua / self.area + S[jj]) / jj
        return float(min(h, techo))


class _Fenwick:
    """Sumas por rango con actualizaciones puntuales, O(log n)."""

    def __init__(self, n):
        self.n = n
        self.t = [0.0] * (n + 1)
        self.vacio = True

    def sumar(self, i, v):
        self.vacio = False
        i += 1
        t, n = self.t, self.n
        while i <= n:
            t[i] += v
            i += i & -i

    def _pref(self, i):
        s, t = 0.0, self.t
        while i > 0:
            s += t[i]
            i -= i & -i
        return s

    def rango(self, a, b):
        if self.vacio:
            return 0.0
        return self._pref(b) - self._pref(a)


def llenar(z, lluvia_m, area_celda, et=None, n_hojas=None, arbol=None, alm=None):
    """Profundidad final del agua [m] para una lluvia uniforme lluvia_m [m].
    Se pueden pasar las estructuras precalculadas para correr varias lluvias."""
    if et is None:
        et, n_hojas = cuencas(z)
    if arbol is None:
        a, b, w = collados(z, et)
        arbol = Arbol(n_hojas, a, b, w)
    if alm is None:
        alm = Almacenamiento(z, et, n_hojas, area_celda)
    T = arbol
    n = T.n

    # agua de lluvia que llega a cada nodo (la de "afuera" se va)
    lluvia = np.zeros(n)
    lluvia[:T.L] = lluvia_m * area_celda * alm.n_celdas[:T.L]
    lluvia[AFUERA] = 0.0
    for N in range(T.L, n):
        lluvia[N] = lluvia[T.hijo[N, 0]] + lluvia[T.hijo[N, 1]]

    # capacidad de cada nodo sin "afuera": V(s_arriba), sumando sus hojas
    cap = np.full(n, np.inf)
    hojas = np.arange(1, T.L)
    hojas = hojas[np.isfinite(T.s_arriba[hojas])]
    pares_h, pares_n = [hojas], [hojas]
    act, cur = hojas, hojas
    while len(act):
        cur = T.padre[cur]
        ok = (cur >= 0)
        act, cur = act[ok], cur[ok]
        ok = ~T.afuera[cur] & np.isfinite(T.s_arriba[cur])
        act, cur = act[ok], cur[ok]
        pares_h.append(act); pares_n.append(cur)
    ph = np.concatenate(pares_h); pn = np.concatenate(pares_n)
    sin_afuera = ~T.afuera[:n] & np.isfinite(T.s_arriba)
    cap[sin_afuera] = 0.0
    np.add.at(cap, pn, alm.volumen(ph, T.s_arriba[pn]))

    # Reparto de arriba hacia abajo. El agua que entra a un subárbol por rebalse de un
    # hermano se anota en la hoja de entrada (árbol de Fenwick sobre el orden DFS de
    # las hojas). Como el recorrido es de arriba hacia abajo, al llegar a un nodo ya
    # están anotadas todas las entradas que le corresponden (las anotan sus ancestros):
    # el agua del nodo es su lluvia + la suma de entradas en su rango de hojas.
    entra = _Fenwick(T.L)
    pos = T.pos_hoja
    ini, fin = T.ini, T.fin
    hijo, entrada, afuera = T.hijo, T.entrada, T.afuera
    L = T.L
    hoja_lago, agua_lago = [], []            # lagos de una sola hoja (se resuelven juntos)
    nivel_hoja = np.full(T.L, np.nan)
    lluvia_l, cap_l = lluvia.tolist(), cap.tolist()
    pila = list(T.raices)
    while pila:
        x = pila.pop()
        agua = lluvia_l[x] + entra.rango(ini[x], fin[x])
        if not afuera[x]:
            agua = min(agua, cap_l[x])
        if x < L:                                     # hoja
            if x != AFUERA and agua > 0:
                hoja_lago.append(x); agua_lago.append(agua)
            continue
        A, B = hijo[x]
        if not afuera[x] and agua >= cap_l[A] + cap_l[B]:
            # un solo lago por encima del collado que separa a los hijos
            hs = T.orden_hojas[ini[x]:fin[x]]
            nivel_hoja[hs] = alm.nivel(hs, agua, T.s_arriba[x])
            continue
        wa = lluvia_l[A] + entra.rango(ini[A], fin[A])
        wb = lluvia_l[B] + entra.rango(ini[B], fin[B])
        # a lo sumo uno de los dos rebalsa (si no, sería un solo lago)
        if wa > cap_l[A]:
            entra.sumar(pos[entrada[x, 1]], wa - cap_l[A])
        elif wb > cap_l[B]:
            entra.sumar(pos[entrada[x, 0]], wb - cap_l[B])
        pila.append(A)
        pila.append(B)
    if hoja_lago:
        hl = np.array(hoja_lago)
        nivel_hoja[hl] = alm.nivel_hojas(hl, np.array(agua_lago), T.s_arriba[hl])

    nivel_celda = np.where(et > 0, nivel_hoja[np.clip(et, 0, None)], np.nan)
    prof = np.where(np.isfinite(nivel_celda) & (nivel_celda > z), nivel_celda - z, 0.0)
    prof[~np.isfinite(z)] = np.nan
    guardada = float(np.nansum(prof) * area_celda)
    total = float(lluvia_m * area_celda * np.isfinite(z).sum())
    return prof, dict(lluvia_total_m3=total, guardada_m3=guardada,
                      sale_m3=total - guardada, n_pozos=int(T.L - 1)), (et, n_hojas, arbol, alm)
