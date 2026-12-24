"""Cuadros de «Nueva fermentación» y de recuperación al iniciar."""
from __future__ import annotations

import datetime as dt
import tkinter as tk
from tkinter import messagebox, ttk

import tiempo
from dialogo_volumen import CamposNutricion, leer_numero
from operacion import CONDICIONES

FORMATOS_FECHA = [f"{dia} {hora}" for dia in ("%Y-%m-%d", "%d/%m/%Y", "%d-%m-%Y") for hora in ("%H:%M:%S", "%H:%M")]
CAMPOS = [("volumen", "Volumen inicial", "L", 1., False), *CONDICIONES]


def leer_fecha(texto):
    for formato in FORMATOS_FECHA:
        try:
            return dt.datetime.strptime(texto.strip(), formato)
        except ValueError:
            continue
    raise ValueError(f"Fecha y hora «{texto.strip()}»: escribe, por ejemplo, 2026-11-23 17:12")


class DialogoFermentacion(tk.Toplevel):
    """Datos de una fermentación. Con `previa` completa una inoculación ya registrada.

    `aceptar(datos)` recibe lote, t0 (None = hora actual), volumen_L, iniciales en
    g/L, con None en lo que falta, y los ajustes de nutrición. Devuelve un mensaje de error, o vacío si resultó."""

    def __init__(self, app, fermentador, aceptar, previa=None):
        super().__init__(app)
        self.app, self.fermentador, self.aceptar, self.previa = app, fermentador, aceptar, previa
        self.title(f"{'Completar condiciones' if previa else 'Nueva fermentación'} – {fermentador}")
        self.resizable(False, False)
        self.transient(app)
        self.protocol("WM_DELETE_WINDOW", self.cerrar)
        self._exactos = {}                      # campo: (texto mostrado, valor sin redondear)
        caja = ttk.Frame(self, padding=12)
        caja.grid(sticky="nsew")
        caja.columnconfigure(1, weight=1)

        origen = ttk.LabelFrame(caja, text="Cargar condiciones")
        origen.grid(row=0, column=0, columnspan=3, sticky="ew", pady=(0, 8))
        origen.columnconfigure(1, weight=1)
        ttk.Label(origen, text="Copiar de:").grid(row=0, column=1, sticky="e", padx=(8, 4))
        self._copiables = {f"{x.fermentador} · {x.lote}": x for x in app.op.abiertas() if x.fermentador != fermentador}
        self.copia = tk.StringVar()
        self.combo = ttk.Combobox(origen, textvariable=self.copia, values=list(self._copiables), width=16,
                                  state="readonly" if self._copiables else "disabled")
        self.combo.grid(row=0, column=2, padx=(0, 4), pady=4)
        self.combo.bind("<<ComboboxSelected>>", lambda _e: self.copiar())

        self.textos = {"lote": tk.StringVar()}
        ttk.Label(caja, text="Código del lote").grid(row=1, column=0, sticky="w", pady=2)
        primera = ttk.Entry(caja, textvariable=self.textos["lote"], width=14, justify="center")
        primera.grid(row=1, column=1, sticky="w", padx=(8, 4))
        for i, (clave, nombre, unidad, *_r) in enumerate(CAMPOS, start=2):
            self.textos[clave] = tk.StringVar()
            ttk.Label(caja, text=nombre).grid(row=i, column=0, sticky="w", pady=2)
            ttk.Entry(caja, textvariable=self.textos[clave], width=14, justify="center").grid(
                row=i, column=1, sticky="w", padx=(8, 4))
            ttk.Label(caja, text=unidad).grid(row=i, column=2, sticky="w")

        marco_inoculacion = ttk.LabelFrame(caja, text="Inoculación (t0)")
        marco_inoculacion.grid(row=9, column=0, columnspan=3, sticky="ew", pady=(10, 4))
        self.modo = tk.StringVar(value="manual" if previa else "ahora")
        self.textos["t0"] = tk.StringVar()
        if not previa:
            ttk.Radiobutton(marco_inoculacion, text="Al presionar «Iniciar»", value="ahora", variable=self.modo).grid(
                row=0, column=0, columnspan=2, sticky="w", padx=4)
        ttk.Radiobutton(marco_inoculacion, text="Fecha y hora:", value="manual", variable=self.modo).grid(
            row=1, column=0, sticky="w", padx=4, pady=(0, 4))
        entrada = ttk.Entry(marco_inoculacion, textvariable=self.textos["t0"], width=20, justify="center")
        entrada.grid(row=1, column=1, padx=4, pady=(0, 4))
        entrada.bind("<Key>", lambda _e: self.modo.set("manual"))

        self.nutricion = CamposNutricion(caja, previa.nutricion if previa else app.op.nutricion, app.op.receta)
        self.nutricion.grid(row=10, column=0, columnspan=3, sticky="ew", pady=4)

        self.nota = tk.StringVar(value="Si falta alguna condición, se registra t0 y el EKF\nparte cuando la completes.")
        ttk.Label(caja, textvariable=self.nota, justify="left").grid(row=11, column=0, columnspan=3, sticky="w", pady=4)
        pie = ttk.Frame(caja)
        pie.grid(row=12, column=0, columnspan=3, sticky="e", pady=(6, 0))
        self.btn_iniciar = ttk.Button(pie, text="Guardar" if previa else "Iniciar", command=self.iniciar)
        self.btn_iniciar.grid(row=0, column=0, padx=4)
        ttk.Button(pie, text="Cancelar", command=self.cerrar).grid(row=0, column=1, padx=4)

        if previa:
            self.textos["lote"].set(previa.lote)
            self.llenar(previa.volumen_L, previa.iniciales)
            self.textos["t0"].set(f"{tiempo.a_fecha(previa.t0):%Y-%m-%d %H:%M:%S}")
        self.bind("<Escape>", lambda _e: self.cerrar())
        primera.focus_set()
        self.grab_set()

    # ----- llenar -----
    def llenar(self, volumen_L, iniciales):
        """Muestra hasta 6 cifras y recuerda el valor completo mientras no se edite."""
        for clave, _n, _u, factor, _c in CAMPOS:
            valor = volumen_L if clave == "volumen" else iniciales.get(clave)
            texto = "" if valor is None else f"{factor * valor:.6g}".replace(".", ",")
            self.textos[clave].set(texto)
            self._exactos[clave] = (texto, valor)

    def copiar(self):
        origen = self._copiables[self.copia.get()]
        self.llenar(origen.volumen_L, origen.iniciales)
        self.nota.set(f"Condiciones copiadas de {origen.fermentador} ({origen.lote}).\nEl código del lote, t0 y la nutrición no se copian.")

    # ----- leer -----
    def leer(self):
        """Datos ingresados. `ValueError` con todo lo que hay que corregir."""
        errores, datos = [], dict(lote=self.textos["lote"].get().strip(), t0=None, iniciales={})
        if not datos["lote"]:
            errores.append("Falta el código del lote.")
        for clave, nombre, unidad, factor, admite_cero in CAMPOS:
            texto, (mostrado, exacto) = self.textos[clave].get(), self._exactos.get(clave, ("", None))
            valor = None
            if texto.strip():
                try:
                    valor = exacto if texto == mostrado else leer_numero(texto) / factor
                    if not 0. <= valor < float("inf") or (valor == 0. and not admite_cero):
                        raise ValueError
                except ValueError:
                    errores.append(f"{nombre}: «{texto.strip()}» no es un valor válido en {unidad}.")
                    continue
            if clave == "volumen":
                datos["volumen_L"] = valor
            else:
                datos["iniciales"][clave] = valor
        if self.modo.get() == "manual":
            try:
                datos["t0"] = tiempo.a_segundos(leer_fecha(self.textos["t0"].get()))
            except ValueError as e:
                errores.append(str(e))
        try:
            datos["nutricion"] = self.nutricion.leer()
        except ValueError as e:
            errores.append(str(e))
        if errores:
            raise ValueError("\n".join(errores))
        return datos

    def iniciar(self):
        try:
            datos = self.leer()
        except ValueError as e:
            messagebox.showerror(self.title(), str(e), parent=self)
            return
        faltan = [n.lower() if k != "N" else n for k, n, *_ in CONDICIONES if datos["iniciales"][k] is None]
        faltan = (["volumen"] if datos["volumen_L"] is None else []) + faltan
        if faltan and not messagebox.askyesno(
                self.title(), f"Falta: {', '.join(faltan)}.\n\n¿Guardar solo la inoculación y completar después? "
                              "El EKF partirá al completarlas, desde t0.", parent=self):
            return
        error = self.aceptar(datos)
        if error:
            messagebox.showerror(self.title(), error, parent=self)
        else:
            self.cerrar()

    def cerrar(self):
        self.grab_release()
        self.destroy()
