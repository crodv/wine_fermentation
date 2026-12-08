"""Reloj offline y correspondencias de las fuentes LAB025–027."""
import numpy as np
import pandas as pd
import pytest

from fermentacion.datos_lab025_027 import preferir_yan_remedido, preparar_lab025_027


@pytest.fixture(scope="module")
def datos():
    return preparar_lab025_027()


def test_inoculacion_y_biomasa_acordada(datos):
    assert set(datos["inoculacion"].index) == {"LAB025", "LAB026", "LAB027"}
    assert datos["inoculacion"].eq(pd.Timestamp("2026-11-23 17:12", tz="America/Santiago")).all()
    inicial = datos["muestras"].query('estado == "X" and sample == 0')
    assert len(inicial) == 3
    assert inicial.valor.eq(.1394).all() and inicial.t_h.eq(0).all()


def test_horas_offline_y_reanalisis(datos):
    # LAB027-6 tiene por error 25/11 en Description de Oculyze. El reloj
    # correcto es el 26/11 14:45 del Excel, para ambos análisis y15/Oculyze.
    muestras = datos["muestras"]
    muestra6 = muestras.loc[muestras.lab.eq("LAB027") & muestras["sample"].eq(6)]
    assert muestra6.sampled_at.eq(pd.Timestamp("2026-11-26 14:45", tz="America/Santiago")).all()
    np.testing.assert_allclose(muestra6.t_h, 69.55)
    primera = muestras.loc[muestras["sample"].eq(1)]
    np.testing.assert_allclose(primera.t_h, 15.55)
    # En las muestras repetidas se usa el último recuento indicado por el
    # usuario; la dilución configurada en Oculyze no se aplica de nuevo.
    for lab, cantidad in (("LAB025", 10), ("LAB026", 10), ("LAB027", 10)):
        bio = muestras.loc[muestras.lab.eq(lab) & muestras.estado.eq("X")]
        assert len(bio) == cantidad
    diluida = muestras.loc[muestras.registro.eq("LAB026-5-DILUIDO")]
    assert diluida.valor.iloc[0] == pytest.approx(40.86 * .8985 * .03)
    v2 = muestras.loc[muestras.registro.eq("LAB027-5-DV2")]
    assert v2.valor.iloc[0] == pytest.approx(42.32 * .9165 * .03)
    assert set(datos["oculyze_anteriores"].Name) == {"LAB026-5", "LAB027-5"}
    assert "LAB026-5" not in set(muestras.registro.loc[muestras.estado.eq("X")])
    assert "LAB027-5" not in set(muestras.registro.loc[muestras.estado.eq("X")])


def test_correccion_y15_no_afecta_muestra7_real(datos):
    quimica = datos["quimica"].set_index("source_label")
    assert quimica.at["LAB027-6", "G"] == 36.70
    assert quimica.at["LAB027-6", "GF"] == 90.65
    assert quimica.at["LAB026-7", "G"] == 25.70
    assert quimica.at["LAB026-7", "N"] == 28
    assert quimica.at["LAB026-9-YAN", "sample"] == 9
    assert quimica.at["LAB026-9-YAN", "N"] == 38
    assert not datos["y15"].duplicated(["source_label", "assay"]).any()


def test_no_fabrica_horas_ni_quimica(datos):
    sin_hora = datos["sin_hora"]
    assert len(sin_hora) == 3  # solo PRE1N; PREINO son las muestras de t = 0
    assert sin_hora.sampled_at.isna().all() and sin_hora.t_h.isna().all()
    assert sin_hora.source_label.str.startswith("PRE1N-").all()
    assert not datos["muestras"].registro.str.startswith("PRE1N-").any()
    postnut = datos["muestras"].loc[datos["muestras"].registro.str.endswith("-POSTNUT")]
    horas_postnut = postnut.set_index("lab").sampled_at.dt.strftime("%Y-%m-%d %H:%M").to_dict()
    assert horas_postnut == {"LAB025": "2026-11-27 10:55", "LAB026": "2026-11-27 10:55",
                            "LAB027": "2026-11-26 16:05"}
    assert "E" not in set(datos["muestras"].estado)
    # Se mantienen las lecturas negativas del instrumento; no se recortan.
    glucosa = datos["muestras"].query('lab == "LAB025" and sample == 9 and estado == "G"')
    assert glucosa.valor.iloc[0] == -1.53
    assert datos["muestras"].query('sample == 2 and estado == "GF"').empty


def test_preino_son_las_muestras_quimicas_de_t0(datos):
    esperadas = {
        "LAB025": {"G": 77.50, "F": 75.83, "GF": 153.33, "N": 252.0},
        "LAB026": {"G": 77.32, "F": 72.87, "GF": 150.19, "N": 249.0},
        "LAB027": {"G": 75.58, "F": 72.60, "GF": 148.18, "N": 245.0},
    }
    muestras = datos["muestras"]
    iniciales = muestras.loc[muestras.registro.str.startswith("PREINO-")]
    assert len(iniciales) == 12
    assert iniciales["sample"].eq(0).all() and iniciales.t_h.eq(0).all()
    for lab, estados in esperadas.items():
        inicial = iniciales.loc[iniciales.lab.eq(lab)].set_index("estado")
        assert set(inicial.index) == set(estados)
        assert inicial.sampled_at.eq(datos["inoculacion"][lab]).all()
        for estado, valor in estados.items():
            assert inicial.at[estado, "valor"] == pytest.approx(valor, abs=1e-12)
            assert len(muestras.loc[muestras.lab.eq(lab) & muestras.estado.eq(estado)
                                    & muestras.t_h.eq(0)]) == 1
    assert not iniciales.fuente.str.contains("sin hora").any()


def test_respaldos_extendidos_y_notas_de_nutricion(datos):
    for registro in datos["registros"].values():
        assert registro.t_h.min() > 0  # no extrapolación hacia la inoculación
        assert registro.timestamp.max().date() == pd.Timestamp("2026-12-02").date()
        assert registro.timestamp.max().hour == 17 or registro.timestamp.max().hour == 16
        assert not registro.duplicated(["lab", "timestamp"]).any()
    eventos = datos["nutricion"].sort_values(["lab", "timestamp"])
    assert eventos.lab.tolist() == ["LAB025", "LAB026", "LAB027"]
    assert eventos.timestamp.dt.strftime("%Y-%m-%d %H:%M").tolist() == [
        "2026-11-27 10:23", "2026-11-27 10:17", "2026-11-26 15:25"]


def test_yan_remedido_de_la_muestra_9(datos):
    # Con dos lecturas de una misma muestra se queda la re-medida, aunque los valores difieran.
    lecturas = pd.DataFrame({"sample": [8, 9, 9], "registro": ["L-8", "L-9", "L-9-YAN"], "valor": [1., 2., 3.]})
    assert preferir_yan_remedido(lecturas, "-YAN").valor.tolist() == [1., 3.]
    # En los datos: LAB025-9 tiene YAN en LAB025-9 y en LAB025-9-YAN; LAB026 y LAB027, solo en -9-YAN.
    sufijo = datos["config"]["modelo"]["yan_remedido"]["sufijo"]
    yan = datos["muestras"].loc[datos["muestras"].estado.eq("N")]
    for lab in ("LAB025", "LAB026", "LAB027"):
        elegidas = preferir_yan_remedido(yan.loc[yan.lab.eq(lab)], sufijo)
        assert elegidas["sample"].is_unique
        assert elegidas.loc[elegidas["sample"].astype(str).eq("9"), "registro"].tolist() == [f"{lab}-9-YAN"]
