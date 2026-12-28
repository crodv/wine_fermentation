"""Panel real de adquisición, control y estimación."""
from __future__ import annotations

import datetime as dt
import json
import math
import time
import traceback
import uuid
from pathlib import Path
from tkinter import messagebox, ttk
import tkinter as tk

import control_tablero as base
import balance
import tiempo
from dialogo_fermentacion import DialogoFermentacion
from dialogo_volumen import DialogoExtraccion, DialogoNutricion, DialogoDosis
from operacion import ACTIVA, PENDIENTE, Operacion
from respaldos import escribir_atomico, leer_estados
from ventana_ekf import VentanaEKF

CIERRES_EN_ESPERA = 2
ESTIMACIONES = [
    ("Glucosa", "G", 1., 1, "g/L"), ("Fructosa", "F", 1., 1, "g/L"),
    ("Etanol", "E", 1., 1, "g/L"), ("Biomasa", "X", 1., 2, "g/L"),
    ("YAN", "N", 1000., 0, "mg N/L"),
]
AMBAR, CELESTE, NEUTRO, GRIS = "#F3C969", "#CFE5F2", "#F2F2F2", "#666666"


def numero(valor, decimales):
    return f"{valor:.{decimales}f}".replace(".", ",")


def segundos():
    return tiempo.a_segundos(dt.datetime.now())


class PanelReal(base.LightFermenterPanel):
    """Panel de un fermentador con el cuadro del EKF."""

    def _build_ui(self):
        super()._build_ui()
        for w in self.grid_slaves():             # hueco para el EKF bajo la medición
            fila = int(w.grid_info()["row"])
            if fila >= 2:
                w.grid(row=fila + 1)
        self.caja_ekf = caja = ttk.LabelFrame(self, text="EKF")
        caja.grid(row=2, column=0, sticky="ew", padx=4, pady=(0, 6))
        caja.columnconfigure((1, 3), weight=1)
        self.ekf_estado = tk.StringVar(value="Iniciando el EKF…")
        ttk.Label(caja, textvariable=self.ekf_estado).grid(row=0, column=0, columnspan=4, sticky="w", padx=4)
        self.ekf_valores = {}
        for i, (etiqueta, columna, *_r) in enumerate(ESTIMACIONES):
            fila, col = 1 + i // 2, 2 * (i % 2)
            ttk.Label(caja, text=etiqueta).grid(row=fila, column=col, sticky="w", padx=(4, 6))
            self.ekf_valores[columna] = tk.StringVar(value="--")
            ttk.Label(caja, textvariable=self.ekf_valores[columna], font=("Segoe UI", 10, "bold")).grid(
                row=fila, column=col + 1, sticky="w")
        acciones = ttk.Frame(caja)
        acciones.grid(row=4, column=0, columnspan=4, sticky="ew", pady=(4, 0))
        acciones.columnconfigure(0, weight=1)
        self.btn_fermentacion = tk.Button(acciones, text="Nueva fermentación", bg=NEUTRO, font=("Segoe UI", 10, "bold"),
                                          command=lambda: self.app.abrir_fermentacion(self.name))
        self.btn_fermentacion.grid(row=0, column=0, sticky="ew", padx=2)
        self.btn_finalizar = tk.Button(acciones, text="Finalizar", bg=NEUTRO, font=("Segoe UI", 10),
                                       command=lambda: self.app.finalizar_fermentacion(self.name))
        self.btn_finalizar.grid(row=0, column=1, sticky="ew", padx=2)
        self._fondo_caja = ttk.Style().lookup("TFrame", "background") or NEUTRO
        self.estado_lote = tk.Label(caja, anchor="w", padx=6, font=("Segoe UI", 10))
        self.estado_lote.grid(row=5, column=0, columnspan=4, sticky="ew", padx=2, pady=(2, 0))
        self.ultima_ventana = tk.StringVar(value="Última ventana: --")
        ttk.Label(caja, textvariable=self.ultima_ventana).grid(row=6, column=0, columnspan=4, sticky="w", padx=4)
        self.volumen = tk.StringVar()
        ttk.Label(caja, textvariable=self.volumen, foreground=GRIS, font=("Segoe UI", 9), justify="left").grid(
            row=7, column=0, columnspan=4, sticky="w", padx=4)
        botones = ttk.Frame(caja)
        botones.grid(row=8, column=0, columnspan=4, sticky="ew", pady=(2, 4))
        botones.columnconfigure((0, 1, 2), weight=1)
        _, self.btn_extraccion, self.btn_nutricion = [
            ttk.Button(botones, text=texto, command=lambda a=abrir: a(self.name))
            for texto, abrir in (("Gráfico EKF", self.app.abrir_ekf), ("Registrar extracción", self.app.abrir_extraccion),
                                 ("Nutrición", self.app.abrir_nutricion))]
        ttk.Button(botones, text="Registrar dosis", command=lambda: self.app.registrar_dosis_manual(self.name)).grid(row=1, column=0, columnspan=3, sticky="ew", pady=2)
        for i, boton in enumerate(botones.winfo_children()[:3]):
            boton.grid(row=0, column=i, sticky="ew", padx=2)

    def _csv_write_row(self):
        self.app.fuente.agregar("T", self.name, segundos(), self.t)
        super()._csv_write_row()

    def _apply_nutricion_state(self, should_run, *, programada=False):
        anterior = self._nut_led_on
        super()._apply_nutricion_state(should_run, programada=programada)
        # Solo una activación iniciada por el calendario abre una dosis automática.
        if programada and self._nut_led_on and not anterior:
            self.app.cambio_bomba(self, True)
        elif self.name in self.app._pulso_en_curso and (not programada or not self._nut_led_on):
            # El bombeo manual puede continuar, pero la dosis programada termina aquí.
            self.app.cambio_bomba(self, False)

    def mostrar_fermentacion(self, ferm):
        """Lote, inoculación, volumen y lo que falta por ingresar."""
        pendiente = ferm is not None and ferm.situacion == PENDIENTE
        self.caja_ekf.configure(text=f"EKF · {ferm.lote}" if ferm else "EKF")
        self.btn_fermentacion.configure(text="Completar condiciones" if pendiente else "Nueva fermentación",
                                        bg=AMBAR if pendiente else NEUTRO)
        self.btn_finalizar.configure(state="normal" if ferm else "disabled")
        if ferm is None:
            texto, fondo = "Sin fermentación en curso", self._fondo_caja
        elif pendiente:
            texto, fondo = "Falta: " + ", ".join(ferm.faltantes), AMBAR
        else:
            texto = f"Inoculado {tiempo.a_fecha(ferm.t0):%d-%m-%Y %H:%M}"
            fondo = CELESTE
        con_volumen = ferm is not None and bool(ferm.volumen_L)
        self.btn_extraccion.configure(state="normal" if con_volumen else "disabled")
        self.btn_nutricion.configure(state="normal" if ferm else "disabled")
        if con_volumen:
            actual, retirado, anadido = ferm.volumen
            self.volumen.set(f"Volumen: {numero(actual, 3)} L (inicial {numero(ferm.volumen_L, 3)} L)\n"
                             f"Retirado: {numero(retirado, 0)} mL · Añadido: {numero(anadido, 0)} mL")
        else:
            self.volumen.set("Volumen: --\nRetirado: -- · Añadido: --")
        self.estado_lote.configure(text=texto, bg=fondo, fg="#191919")

    def mostrar_ekf(self, ferm, filas, ahora, pendientes, error, iniciando):
        if error:
            self.ekf_estado.set("EKF pendiente de actualización")
        elif ferm is None:
            self.ekf_estado.set("Sin estimación")
        elif ferm.situacion == ACTIVA and pendientes > CIERRES_EN_ESPERA + 1:
            self.ekf_estado.set(f"Reconstruyendo: faltan {pendientes} cierres")
        else:
            espera = f" · calculando {pendientes}" if pendientes else ""
            self.ekf_estado.set(f"Hora del lote: {numero(max(ferm.hora(ahora), 0.), 1)} h{espera}")
        ultima = filas[-1] if filas else None
        for _, columna, factor, decimales, unidad in ESTIMACIONES:
            self.ekf_valores[columna].set("--" if ultima is None else
                                          f"{numero(factor * ultima[columna], decimales)} ± "
                                          f"{numero(1.96 * factor * ultima[f'sd_{columna}'], decimales)} {unidad}")
        if ultima is None:
            self.ultima_ventana.set("Última ventana: --")
        else:
            texto = "Actualizado" if ultima["asimilada"] else "Predicción"
            self.ultima_ventana.set(f"Última ventana, {numero(ultima['t_h'], 1)} h: {texto}")



class AppReal(base.App):
    def __init__(self, fuente, gestor, respaldos, ajustes, mediana, parametros, nutricion, documentos):
        self.fuente, self.gestor, self.respaldos = fuente, gestor, respaldos
        self.op = Operacion(("F1", "F2", "F3"), fuente, gestor, respaldos, ajustes, mediana,
                            parametros, nutricion, max((d["corrida"] for d in documentos), default=0)+1)
        self._graficos_ekf = {}
        self._dialogo = None
        self._listo = False
        self._ultimo_envio = 0.
        self._reintentar = {}
        self._pulso_en_curso = {}
        self._ruta_pulsos = respaldos.carpeta / "Backup/pulsos_pendientes.json"
        self._ruta_control = respaldos.carpeta / "Backup/control.json"
        self._control_guardado = ""
        self.caudal_bomba = float(json.loads(
            (Path(__file__).resolve().parent / "configs/nutricion.json").read_text("utf8")
        )["parametro_bomba_mL_s"])
        self._pulsos = json.loads(self._ruta_pulsos.read_text("utf8")) if self._ruta_pulsos.exists() else {}
        self._estado_error = {}
        base.LightFermenterPanel = PanelReal
        super().__init__()
        self.title("Panel de fermentadores")
        self._recuperar_control()
        for d in documentos:
            if d["situacion"] != "finalizada":
                try:
                    ahora = segundos()
                    pendiente = self._pulsos.get(d["fermentador"])
                    if pendiente and pendiente["estado"] == "terminada":
                        ahora = min(ahora, pendiente["fin"] - .001)
                    self.op.recuperar(d, ahora)
                except Exception:
                    traceback.print_exc()
        try:
            self._procesar_pulsos()
        except Exception as e:
            self._anotar_error("Nutrición", e)
        self._listo = True
        self._tick()

    def _recuperar_control(self):
        if not self._ruta_control.exists():
            return
        try:
            datos = json.loads(self._ruta_control.read_text("utf8"))
            for p in self.ferms:
                d = datos.get(p.name, {})
                if not d:
                    continue
                p.cal_sp, p.cal_nut = d["cal_sp"], d["cal_nut"]
                for valor, entrada, clave in ((p.sp, p.sp_entry, "sp"), (p.band, p.band_entry, "band"),
                                               (p.freq_nut, p.freq_entry, "freq")):
                    valor.set(d[clave])
                    entrada.set(str(d[clave]))
                p.manual_mode.set(d["manual"])
                p._last_min = dt.datetime.now().strftime("%Y-%m-%d %H:%M")
        except Exception as e:
            self._anotar_error("Control", e)

    def _guardar_control(self):
        datos = {p.name: dict(cal_sp=p.cal_sp, cal_nut=p.cal_nut, sp=p.sp.get(), band=p.band.get(),
                              freq=p.freq_nut.get(), manual=p.manual_mode.get()) for p in self.ferms}
        texto = json.dumps(datos, ensure_ascii=False, sort_keys=True)
        if texto != self._control_guardado:
            escribir_atomico(self._ruta_control, texto)
            self._control_guardado = texto

    def _anotar_error(self, clave, exc):
        mensaje = str(exc)
        if self._estado_error.get(clave) != mensaje:
            print(f"[{clave}] {mensaje}", flush=True)
        self._estado_error[clave] = mensaje

    def _guardar_pulsos(self):
        escribir_atomico(self._ruta_pulsos, json.dumps(self._pulsos, ensure_ascii=False, indent=2))

    def cambio_bomba(self, panel, activa):
        """Registra una activación programada; calcula la dosis al finalizarla."""
        f = panel.name
        try:
            if activa:
                ferm = self.op.actuales[f]
                if f in self._pulsos:
                    self._anotar_error(f, "Hay una nutrición anterior por confirmar")
                    return
                if ferm is None or not ferm.volumen_L:
                    return
                datos = dict(id=uuid.uuid4().hex, corrida=ferm.corrida, inicio=segundos(), origen="calendario",
                             fec=panel.freq_nut.get(), ajustes=dict(ferm.nutricion), estado="activa")
                self._pulsos[f] = datos
                self._pulso_en_curso[f] = time.monotonic()
                self._guardar_pulsos()
            else:
                inicio = self._pulso_en_curso.pop(f, None)
                if inicio is None:
                    return
                datos = self._pulsos[f]
                datos["fin"] = segundos()
                datos["duracion_s"] = max(0., time.monotonic()-inicio)
                datos["estado"] = "terminada"
                if ((self.hw.sim_gpio and not base.SIMULADOR) or datos["fec"] != 1000
                        or datos["ajustes"]["modalidad"] != balance.LIQUIDA):
                    datos["estado"] = "confirmar"
                self._guardar_pulsos()
                self._procesar_pulsos()
        except Exception as e:
            self._anotar_error("nutrición "+f, e)

    def _procesar_pulsos(self):
        for f, datos in list(self._pulsos.items()):
            if datos["estado"] != "terminada":
                continue
            if datos.get("origen") != "calendario":
                datos["estado"] = "confirmar"
                self._guardar_pulsos()
                continue
            ferm = self.op.actuales[f]
            if ferm is None or ferm.corrida != datos["corrida"]:
                continue
            ajustes = dict(datos["ajustes"])
            volumen = self.caudal_bomba * datos["duracion_s"]
            if volumen <= 0. or ajustes["volumen_mL"] <= 0.:
                continue
            factor = volumen / ajustes["volumen_mL"]
            ajustes.update(volumen_mL=volumen, fda_g=ajustes["fda_g"]*factor, sfx_g=ajustes["sfx_g"]*factor)
            self.op.registrar_dosis(f, ajustes, datos["fin"], datos["id"])
            self._pulsos.pop(f)
            self._guardar_pulsos()

    def registrar_dosis_manual(self, f):
        ferm = self.op.actuales[f]
        if ferm is None or not ferm.volumen_L:
            messagebox.showinfo("Nutrición", "Registra primero el lote y su volumen.", parent=self)
            return
        if any(p.name == f and p._nut_led_on for p in self.ferms):
            messagebox.showinfo("Nutrición", "Espera a que termine la bomba.", parent=self)
            return
        def aceptar(fermentador, ajustes, ahora):
            pendiente = self._pulsos.get(f)
            self.op.registrar_dosis(fermentador, ajustes, ahora, pendiente["id"] if pendiente else None)
            if pendiente:
                self._pulsos.pop(f)
                self._guardar_pulsos()
        self._abrir_cuadro(f, DialogoDosis, self.op.receta, accion=aceptar)
        if self.dialogo_abierto:
            self._dialogo.title("Registrar dosis aplicada")

    def _co2_backup_write_row(self, fermenter, ts, flow, flow_filt, current_ma, voltage, status):
        if base.SIMULADOR or not self.flow_readers[fermenter].sim:
            self.fuente.agregar("CO2", fermenter, tiempo.a_segundos(ts), flow)
        super()._co2_backup_write_row(fermenter, ts, flow, flow_filt, current_ma, voltage, status)

    def _tick(self):
        if self._closing or not self._listo:
            return
        try:
            self.clock_var.set(base.now_str())
            for p in self.ferms:
                try:
                    p.update_process()
                except Exception as e:
                    self._anotar_error("Control "+p.name, e)
            try:
                self._flow_tick()
            except Exception as e:
                self._anotar_error("CO2", e)
            ahora = segundos()
            try:
                self.fuente.guardar()
                self._procesar_pulsos()
                self.op.recibir(ahora)
                real = time.monotonic()
                if real-self._ultimo_envio >= 5.:
                    self.op.alimentar(ahora)
                    self._guardar_control()
                    self._ultimo_envio = real
                # Un proceso fallido se recupera desde el último cierre persistido.
                for f in tuple(self.gestor.errores):
                    ferm = self.op.actuales[f]
                    if ferm and ferm.situacion == ACTIVA and real >= self._reintentar.get(f, 0.) and not self.op.aviso_disco:
                        self._reintentar[f] = real + 60.
                        estado = json.loads(self.op._ultimo_estado.get(f, "null"))
                        self.op.series[f] = self.respaldos.cierres(ferm.corrida, estado["cierres"]) if estado else []
                        self.op._arrancar(ferm, ahora, estado)
            except Exception as e:
                self._anotar_error("Respaldo/EKF", e)
            for panel in self.ferms:
                f = panel.name
                ferm = self.op.actuales[f]
                panel.mostrar_fermentacion(ferm)
                panel.mostrar_ekf(ferm, self.op.series[f], ahora, self.op.pendientes(f),
                                   self.gestor.errores.get(f), self.gestor.iniciando)
                if f in self._pulsos and f not in self._pulso_en_curso:
                    panel.ultima_ventana.set("Nutrición por confirmar")
                if not math.isfinite(panel.t):
                    panel.ultima_ventana.set("Temperatura no disponible")
                elif self.op.aviso_disco:
                    panel.ultima_ventana.set("Respaldo pendiente")
        finally:
            if not self._closing:
                self._tick_job = self.after(1000, self._tick)

    def on_close(self):
        try:
            self._guardar_control()
        except Exception:
            traceback.print_exc()
        try:
            super().on_close()
        finally:
            try:
                self.fuente.guardar()
                self._procesar_pulsos()
                self.op.recibir(segundos())
            except Exception:
                traceback.print_exc()

    # ----- fermentaciones -----
    @property
    def dialogo_abierto(self):
        return self._dialogo is not None and bool(self._dialogo.winfo_exists())

    def abrir_fermentacion(self, fermentador):
        """Registrar las condiciones iniciales en la hora real."""
        if self.dialogo_abierto:
            self._dialogo.lift()
            return
        ferm = self.op.actuales[fermentador]
        pendiente = ferm if ferm is not None and ferm.situacion == PENDIENTE else None

        def aceptar(datos):
            if ferm is not None and pendiente is None and not messagebox.askyesno(
                    "Nueva fermentación", f"{fermentador} tiene en curso {ferm.lote}. ¿Finalizarla y empezar "
                                          f"{datos['lote']}?", parent=self._dialogo):
                return "No se inició la fermentación."
            t0 = datos.pop("t0")
            datos["t0"] = float(int(segundos())) if t0 is None else t0
            try:
                (self.op.completar if pendiente else self.op.registrar)(fermentador, ahora=segundos(), **datos)
            except (ValueError, OSError) as e:
                return str(e)
            return ""

        self._dialogo = DialogoFermentacion(self, fermentador, aceptar, pendiente)

    def _abrir_cuadro(self, fermentador, clase, *args, accion):
        """Cuadro de volumen o de nutrición. `accion(valor)` lo registra a la hora del reloj."""
        if self.dialogo_abierto:
            self._dialogo.lift()
            return

        def aceptar(valor):
            try:
                accion(fermentador, valor, segundos())
            except (ValueError, OSError) as e:
                return str(e)
            return ""

        self._dialogo = clase(self, self.op.actuales[fermentador], *args, aceptar)

    def abrir_extraccion(self, fermentador):
        self._abrir_cuadro(fermentador, DialogoExtraccion, accion=self.op.extraer)

    def abrir_nutricion(self, fermentador):
        self._abrir_cuadro(fermentador, DialogoNutricion, self.op.receta, accion=self.op.ajustar_nutricion)

    def finalizar_fermentacion(self, fermentador):
        ferm = self.op.actuales[fermentador]
        if ferm and messagebox.askyesno("Finalizar", f"¿Finalizar {ferm.lote} en {fermentador}?\n"
                                                     "Sus respaldos se conservan."):
            try:
                self.op.finalizar(fermentador, segundos())
            except OSError as e:
                messagebox.showerror("Finalizar", f"No se pudo guardar.\n{e}")

    def abrir_ekf(self, fermentador):
        existente = self._graficos_ekf.get(fermentador)
        if existente is not None and existente.top.winfo_exists():
            existente.top.lift()
            return
        self._graficos_ekf[fermentador] = VentanaEKF(self, fermentador)

