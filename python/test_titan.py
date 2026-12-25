"""Checks for the Titan lander simulation. Run with:  python -m pytest -q python"""
import math

import numpy as np
import pytest

import titan_gnc_tvc as T

QUIET = dict(gyroSigma=0.0, gyroBiasResid=0.0, accSigma=0.0, radarSigma0=0.0, radarSigmaK=0.0, dopSigma0=0.0,
             dopSigmaK=0.0, trnSigma=0.0, navPosErr=np.zeros(3), navVelErr=0.0, navAttErr=0.0, massEstErr=0.0)


@pytest.fixture(scope="module")
def nominal():
    return T.simulate(seed=7, verbose=False)


def test_titan_surface_conditions():
    P = T.params()
    atm = T.build_atmosphere(P)
    assert T.gravity(0, P) == pytest.approx(1.354, abs=0.002)          # Titan surface gravity, m/s2
    assert T.atm_lookup(atm, 0)[2] == pytest.approx(5.4, abs=0.1)      # Huygens measured about 5.4 kg/m3


def test_pressure_carries_the_weight_of_the_air_above():
    P = T.params()
    atm = T.build_atmosphere(P)
    h = np.arange(len(atm.p)) * atm.dh
    g = P.GM / (P.Rt + h) ** 2
    weight = np.sum(0.5 * (atm.rho[1:] * g[1:] + atm.rho[:-1] * g[:-1]) * atm.dh)
    assert atm.p[0] - atm.p[-1] == pytest.approx(weight, rel=1e-3)


def test_quaternion_turns_the_nose_to_where_it_should_point():
    a, b = np.array([1.0, 0.2, -0.3]), np.array([-0.4, 0.5, 0.9])
    R = T.quat2R(T.q_from_two_vec(a, b))
    assert R @ (a / np.linalg.norm(a)) == pytest.approx(b / np.linalg.norm(b))
    assert R @ R.T == pytest.approx(np.eye(3))


def test_nominal_landing_meets_every_requirement(nominal):
    assert all(T._check(nominal))


def test_propellant_matches_the_thrust_history(nominal):
    L, P = nominal["log"], nominal["params"]
    burned = np.trapezoid(L["X"][:, 16], L["t"]) / (P.Isp * P.g0)
    assert burned == pytest.approx(nominal["propUsed"], rel=2e-3)


@pytest.mark.parametrize("engine", [1, 2, 3, 4])
def test_lands_with_any_one_engine_out(engine):
    assert all(T._check(T.simulate(seed=7, verbose=False, engFailIdx=engine)))


def test_does_not_steer_while_the_air_would_reverse_it():
    P = T.params()
    P.atm = T.build_atmosphere(P)
    C = T.init_controller(np.concatenate(([-60, 30, 700, 0, 0, -28.0], [math.sqrt(.5), 0, -math.sqrt(.5), 0], np.zeros(3),
                                          [P.m0, 0, 0, 0])), P, np.random.default_rng(1))
    C.pE, C.vE = np.array([-60.0, 30.0, 700.0]), np.array([0.0, 0.0, -28.0])
    assert np.linalg.norm(T.guide(C, P)[0:2]) == 0.0
    C.pE, C.vE = np.array([-60.0, 30.0, 340.0]), np.array([0.0, 0.0, -13.0])
    F = T.guide(C, P)
    assert F[0] > 0 > F[1]                                              # now it pushes towards the target


def test_perfect_sensors_and_half_the_time_step_give_the_same_landing():
    a = T.simulate(verbose=False, **QUIET)
    b = T.simulate(verbose=False, dt=0.005, **QUIET)
    assert a["landErr"] < 0.5
    assert b["tFlight"] == pytest.approx(a["tFlight"], abs=0.05)
    assert b["propUsed"] == pytest.approx(a["propUsed"], rel=2e-3)
