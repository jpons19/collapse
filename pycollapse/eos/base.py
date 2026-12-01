"""Interfaz comun para las ecuaciones de estado.

Todas las EOS trabajan con arrays de numpy en unidades geometricas:
    rho  : densidad barionica en reposo  [km^-2]
    eps  : energia interna especifica    [adimensional, c=1]
    ye   : fraccion electronica (ignorada por las EOS que no la usan)

y devuelven presion y velocidad del sonido relativista al cuadrado.
"""


class EOS:
    uses_ye = False

    def press_cs2(self, rho, eps, ye=None):
        """Devuelve (p, cs2) con cs2 = (dp/drho|eps + p/rho^2 dp/deps|rho) / h."""
        raise NotImplementedError

    def press(self, rho, eps, ye=None):
        return self.press_cs2(rho, eps, ye)[0]

    def eps_cold(self, rho, ye=None):
        """Energia interna minima (T=0) para una densidad dada; se usa como suelo."""
        raise NotImplementedError

    def eps_from_press(self, rho, p, ye=None):
        """Inversa de p(rho, eps): la usa la reconstruccion en presion."""
        raise NotImplementedError

    def subset(self, idx):
        """EOS para un subconjunto de celdas (las EOS con datos por celda lo sobrescriben)."""
        return self

    def doubled(self):
        """EOS para dos copias concatenadas de las mismas celdas (caras L y R)."""
        return self

    def temperature(self, rho, eps, ye=None):
        return None
