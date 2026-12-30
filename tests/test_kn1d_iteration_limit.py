from pathlib import Path

import pytest
from scipy.io import readsav

from KN1DPy.kn1d import kn1d


def test_kn1d_warns_when_outer_iteration_limit_is_reached(
    capsys, monkeypatch, tmp_path
):
    input_path = (
        Path(__file__).parent / "input" / "cmod_test_in.sav"
    ).resolve()
    sav = readsav(str(input_path))
    monkeypatch.chdir(tmp_path)
    config = {
        "kinetic_h": {"mesh_size": 4, "ion_rate": "janev"},
        "kinetic_h2": {"mesh_size": 4},
    }

    with pytest.warns(
        UserWarning, match="Non-zero value of fb detected"
    ):
        result = kn1d(
            x=sav["x"],
            xlimiter=sav["xlimiter"],
            xsep=sav["xsep"],
            GaugeH2=sav["GaugeH2"],
            mu=sav["mu"],
            Ti=sav["Ti"] * 1.0e3,
            Te=sav["Te"] * 1.0e3,
            n=sav["n"] * 1.0e20,
            vxi=sav["vxi"],
            LC=sav["LC"],
            PipeDia=sav["PipeDia"],
            truncate=0.0,
            max_gen=1,
            max_iter=1,
            config=config,
        )
    assert (
        "fH/fH2 loop reached 1 iterations without converging"
        in capsys.readouterr().out
    )
    assert result.coupled_convergence_status == "iteration_limit"
    assert result.coupled_iterations == 1
