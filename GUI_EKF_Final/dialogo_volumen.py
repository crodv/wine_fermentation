"""Cuadros de «Registrar extracción» y «Nutrición», y los campos de nutrición que comparten."""
from __future__ import annotations

import tkinter as tk
from tkinter import messagebox, ttk

import balance
from operacion import sello


def leer_numero(texto):
    """Acepta coma o punto decimal."""
    return float(texto.strip().replace(",", "."))


def mililitros(litros):
    return f"{1000. * litros:.6g} mL".replace(".", ",")


class CamposNutricion(ttk.LabelFrame):
    """Modalidad, dosis por reactor y volumen de solución. `leer` entrega los ajustes de `balance`."""

    CANTIDADES = [("fda_g", "FDA", "g"), ("sfx_g", "SFX", "g"), ("volumen_mL", "Volumen", "mL")]

    def __init__(self, padre, ajustes, receta):
        super().__init__(padre, text="Nutrición por reactor")
        self.receta = receta
        self.modalidad = tk.StringVar(value=ajustes["modalidad"])
        opciones = ttk.Frame(self)
        opciones.grid(row=0, column=0, columnspan=9, sticky="w")
        for i, (clave, nombre) in enumerate(balance.NOMBRES.items()):
            ttk.Radiobutton(opciones, text=nombre, value=clave, variable=self.modalidad).grid(row=0, column=i, padx=4)
        self.textos, self.entradas = {}, {}
        for i, (clave, nombre, unidad) in enumerate(self.CANTIDADES):
            self.textos[clave] = tk.StringVar(value=f"{ajustes[clave]:g}".replace(".", ","))
            ttk.Label(self, text=nombre).grid(row=1, column=3 * i, sticky="w", padx=(6, 2), pady=2)
            self.entradas[clave] = ttk.Entry(self, textvariable=self.textos[clave], width=5, justify="center")
            self.entradas[clave].grid(row=1, column=3 * i + 1)
            ttk.Label(self, text=unidad).grid(row=1, column=3 * i + 2, sticky="w", padx=(2, 4))
        self.aporte = tk.StringVar()
        ttk.Label(self, textvariable=self.aporte).grid(row=2, column=0, columnspan=9, sticky="w", padx=6, pady=(0, 4))
        for variable in (self.modalidad, *self.textos.values()):
            variable.trace_add("write", lambda *_: self._actualizar())
        self._actualizar()

    def _actualizar(self):
        liquida = self.modalidad.get() == balance.LIQUIDA
        self.entradas["volumen_mL"].configure(state="normal" if liquida else "disabled")
        try:
            ajustes = self.leer()
            masa = 1000. * balance.masa_nitrogeno(ajustes["fda_g"], ajustes["sfx_g"], self.receta)
            self.aporte.set(f"Aporta {masa:.1f} mg N".replace(".", ",")
                            + (f" en {ajustes['volumen_mL']:g} mL".replace(".", ",") if liquida else ", sin sumar volumen"))
        except ValueError:
            self.aporte.set("Aporta --")

    def leer(self):
        """`ValueError` con lo que hay que corregir."""
        errores, ajustes = [], dict(modalidad=self.modalidad.get())
        for clave, nombre, unidad in self.CANTIDADES:
            texto, usado = self.textos[clave].get(), clave != "volumen_mL" or ajustes["modalidad"] == balance.LIQUIDA
            try:
                valor = leer_numero(texto)
                if not 0. <= valor < float("inf") or (clave == "volumen_mL" and valor == 0.):
                    raise ValueError
            except ValueError:
                if usado:
                    errores.append(f"{nombre} de la nutrición: «{texto.strip()}» no es un valor válido en {unidad}.")
                valor = 0.
            ajustes[clave] = valor
        if errores:
            raise ValueError("\n".join(errores))
        return ajustes


class _Cuadro(tk.Toplevel):
    def __init__(self, app, titulo, confirmar):
        super().__init__(app)
        self.title(titulo)
        self.resizable(False, False)
        self.transient(app)
        self.protocol("WM_DELETE_WINDOW", self.cerrar)
        self.caja = ttk.Frame(self, padding=12)
        self.caja.grid(sticky="nsew")
        pie = ttk.Frame(self.caja)
        pie.grid(row=9, column=0, columnspan=3, sticky="e", pady=(10, 0))
        self.btn_confirmar = ttk.Button(pie, text="Confirmar", command=confirmar)
        self.btn_confirmar.grid(row=0, column=0, padx=4)
        ttk.Button(pie, text="Cancelar", command=self.cerrar).grid(row=0, column=1, padx=4)
        self.bind("<Return>", lambda _e: self.btn_confirmar.invoke())
        self.bind("<Escape>", lambda _e: self.cerrar())
        self.grab_set()

    def error(self, texto):
        messagebox.showerror(self.title(), texto, parent=self)

    def cerrar(self):
        self.grab_release()
        self.destroy()


class DialogoExtraccion(_Cuadro):
    """Volumen que se retira y no vuelve al reactor. `aceptar(mL)` devuelve un error, o vacío si resultó."""

    def __init__(self, app, ferm, aceptar):
        super().__init__(app, f"Registrar extracción – {ferm.fermentador} · {ferm.lote}", self.confirmar)
        self.actual, self.aceptar = ferm.volumen[0], aceptar
        self.retirado, self.resultante = tk.StringVar(), tk.StringVar(value="--")
        for i, nombre in enumerate(("Volumen actual", "Volumen retirado", "Volumen resultante")):
            ttk.Label(self.caja, text=nombre).grid(row=i, column=0, sticky="w", pady=2, padx=(0, 12))
        ttk.Label(self.caja, text=mililitros(self.actual)).grid(row=0, column=1, columnspan=2, sticky="w")
        entrada = ttk.Entry(self.caja, textvariable=self.retirado, width=8, justify="center")
        entrada.grid(row=1, column=1, sticky="w")
        ttk.Label(self.caja, text="mL").grid(row=1, column=2, sticky="w", padx=4)
        ttk.Label(self.caja, textvariable=self.resultante, font=("Segoe UI", 10, "bold")).grid(
            row=2, column=1, columnspan=2, sticky="w")
        ttk.Label(self.caja, text="Registra solo lo que no se devuelve al reactor.").grid(
            row=3, column=0, columnspan=3, sticky="w", pady=(8, 0))
        self.retirado.trace_add("write", lambda *_: self._actualizar())
        self._actualizar()
        entrada.focus_set()

    def leer(self):
        try:
            volumen = leer_numero(self.retirado.get())
        except ValueError:
            return None
        return volumen if 0. < volumen < 1000. * self.actual else None

    def _actualizar(self):
        volumen = self.leer()
        self.resultante.set("--" if volumen is None else mililitros(self.actual - volumen / 1000.))
        self.btn_confirmar.configure(state="disabled" if volumen is None else "normal")

    def confirmar(self):
        error = self.aceptar(self.leer())
        if error:
            self.error(error)
        else:
            self.cerrar()


class DialogoNutricion(_Cuadro):
    """Ajustes de las nutriciones que aún no ocurren, y las que ya se registraron."""

    def __init__(self, app, ferm, receta, aceptar):
        super().__init__(app, f"Nutrición – {ferm.fermentador} · {ferm.lote}", self.confirmar)
        self.aceptar = aceptar
        self.campos = CamposNutricion(self.caja, ferm.nutricion, receta)
        self.campos.grid(row=0, column=0, sticky="ew")
        texto = "Se aplica a las nutriciones que aún no ocurren."
        for e in ferm.nutriciones:
            texto += f"\nYa registrada, {sello(e['s'])}:\n{balance.describir(e, receta)}"
        ttk.Label(self.caja, text=texto, justify="left").grid(row=1, column=0, sticky="w", pady=(8, 0))

    def confirmar(self):
        try:
            error = self.aceptar(self.campos.leer())
        except ValueError as e:
            error = str(e)
        if error:
            self.error(error)
        else:
            self.cerrar()


class DialogoDosis(_Cuadro):
    """Registra una dosis que ya se aplicó al reactor."""

    def __init__(self, app, ferm, receta, aceptar):
        super().__init__(app, f"Registrar dosis – {ferm.fermentador} · {ferm.lote}", self.confirmar)
        self.aceptar = aceptar
        self.campos = CamposNutricion(self.caja, ferm.nutricion, receta)
        self.campos.grid(row=0, column=0, sticky="ew")
        ttk.Label(self.caja, text="Indica la masa y el volumen efectivamente incorporados.").grid(
            row=1, column=0, sticky="w", pady=(8, 0))

    def confirmar(self):
        try:
            error = self.aceptar(self.campos.leer())
        except ValueError as e:
            error = str(e)
        if error:
            self.error(error)
        else:
            self.cerrar()
