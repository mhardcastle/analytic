from functools import partial

import numpy as np
import pytest
from scipy.integrate import ODEintWarning
from scipy.optimize import brentq

import solver
from synch_constants import Myr, c, eV, kpc


@pytest.fixture
def model():
    return solver.Evolve_RG("beta", kT=2e3 * eV, p0=1e-11, rc=10 * kpc, beta=1.5)


def test_velocity_near_sound_speed_plateau(model):
    # A state near the integration failure in #2. A small change in the
    # residual here used to give two sound speeds, far from the fixed point.
    model.Q = 3.1622776601683792e38
    model.tstop = 400 * Myr
    model.ndict = {}
    lengths = np.array([11159.7823 * (1 - 1e-6), 102.0494]) * kpc
    time = 115.512358 * Myr

    def residual(speed):
        velocity = model.dL_dt_vest(lengths, time, speed)
        return speed - solver.vcomb(velocity, lengths)

    speed = brentq(residual, model.cs(0), c)
    expected = model.dL_dt_vest(lengths, time, speed)
    np.testing.assert_allclose(model.iter_dLdt(lengths, time), expected, rtol=1e-6)


def test_exact_midpoint_is_a_solution(model, monkeypatch):
    monkeypatch.setattr(model, "cs", lambda r: 1.0)
    monkeypatch.setattr(model, "dL_dt_vest", lambda L, t, v: np.full(2, 5.0 - v))
    np.testing.assert_array_equal(model.iter_dLdt([1, 1], 1), [2.5, 2.5])


def test_integration_failure_stops_before_postprocessing(model, monkeypatch):
    monkeypatch.setattr(solver, "odeint", partial(solver.odeint, mxstep=1))
    with pytest.raises(RuntimeError, match="Failed to integrate") as error:
        model.solve(1e38, np.array([1e-6, 1.0]) * Myr)
    assert isinstance(error.value.__cause__, ODEintWarning)
    assert not hasattr(model, "results")
