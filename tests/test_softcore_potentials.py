from pathlib import Path

import numpy as np
import pandas as pd
import pytest

openmm = pytest.importorskip("openmm")
from openmm import unit

from calvados import sim
from calvados.cfg import Components, Config


def gen_params_dh(temp, ionic):
    kT = 8.3145 * temp * 1e-3
    epsw = 5321 / temp + 233.76 - 0.9297 * temp + 0.1417e-2 * temp * temp - 0.8292e-6 * temp**3
    lB = 1.6021766**2 / (4 * np.pi * 8.854188 * epsw) * 6.02214076 * 1000 / kT
    eps_yu = lB * kT
    k_yu = np.sqrt(8 * np.pi * lB * ionic * 6.02214076 / 10)
    return eps_yu, k_yu


def lj_potential(r, eps, sig):
    r = np.asarray(r, dtype=float)
    return 4 * eps * ((sig / r) ** 12 - (sig / r) ** 6)


def d_lj_dr(r, eps, sig):
    r = np.asarray(r, dtype=float)
    return 24 * eps * (sig**6 / r**7 - 2 * sig**12 / r**13)


def ah_default_exact(r, eps, sig, lam, rc):
    r = np.asarray(r, dtype=float)
    rmin = 2 ** (1 / 6) * sig
    lj = lj_potential(r, eps, sig)
    lj_rc = lj_potential(rc, eps, sig)
    inner = lj - lam * lj_rc + eps * (1 - lam)
    outer = lam * (lj - lj_rc)
    return np.where(r <= rc, np.where(r < rmin, inner, outer), 0.0)


def sc_lj_rt(r, eps, sig, rt_dimless):
    r = np.asarray(r, dtype=float)
    if rt_dimless <= 0:
        return lj_potential(r, eps, sig)

    rmin = 2 ** (1 / 6) * sig
    rt = min(rt_dimless * sig, rmin - 1e-8)
    u_rt = lj_potential(rt, eps, sig)
    du_rt = d_lj_dr(rt, eps, sig)
    b = -du_rt / (2.0 * rt)
    a = u_rt + b * rt**2
    u_sc = a - b * r**2
    u_lj = lj_potential(r, eps, sig)
    return np.where(r < rt, u_sc, u_lj)


def ah_rt_exact(r, eps, sig, lam, rc, rt_dimless):
    r = np.asarray(r, dtype=float)
    if rt_dimless <= 0:
        return ah_default_exact(r, eps=eps, sig=sig, lam=lam, rc=rc)

    rmin = 2 ** (1 / 6) * sig
    lj_rc = lj_potential(rc, eps, sig)
    lj_spliced = sc_lj_rt(r, eps=eps, sig=sig, rt_dimless=rt_dimless)
    lj_plain = lj_potential(r, eps, sig)
    inner = lj_spliced - lam * lj_rc + eps * (1 - lam)
    outer = lam * (lj_plain - lj_rc)
    return np.where(r <= rc, np.where(r < rmin, inner, outer), 0.0)


def dh_default_exact(r, qi, qj, eps, k, rc):
    r = np.asarray(r, dtype=float)
    shift = np.exp(-k * rc) / rc
    u = qi * qj * eps * (np.exp(-k * r) / r - shift)
    return np.where(r <= rc, u, 0.0)


def d_dh_dr(r, qi, qj, eps, k):
    r = np.asarray(r, dtype=float)
    return qi * qj * eps * np.exp(-k * r) * (-k / r - 1 / r**2)


def dh_rt_exact(r, qi, qj, temp, ionic, rc, rt_dimless, sig):
    r = np.asarray(r, dtype=float)
    eps, k = gen_params_dh(temp, ionic)
    if rt_dimless <= 0:
        return dh_default_exact(r, qi=qi, qj=qj, eps=eps, k=k, rc=rc)

    rmin = 2 ** (1 / 6) * sig
    rt = min(rt_dimless * sig, rmin - 1e-8)
    u_rt = dh_default_exact(rt, qi=qi, qj=qj, eps=eps, k=k, rc=rc)
    du_rt = d_dh_dr(rt, qi=qi, qj=qj, eps=eps, k=k)
    b = -du_rt / (2.0 * rt)
    a = u_rt + b * rt**2
    u_sc = a - b * r**2
    u_dh = dh_default_exact(r, qi=qi, qj=qj, eps=eps, k=k, rc=rc)
    return np.where(r <= rc, np.where(r < rt, u_sc, u_dh), 0.0)


def make_two_bead_softcore_system(tmp_path, rt):
    cwd = Path.cwd()
    data = cwd / "tests" / "data"
    sysname = f"R_D_sc_rt_{str(rt).replace('.', '_')}"
    path = tmp_path / sysname
    path.mkdir(parents=True)

    config = Config(
        sysname=sysname,
        box=[9, 9, 9],
        temp=293.15,
        ionic=0.15,
        pH=7.0,
        topol="grid",
        wfreq=1,
        logfreq=1,
        steps=5,
        platform="CPU",
        restart=None,
        verbose=False,
        report_potential_energy=True,
        random_number_seed=12345,
        minimize_energy=False,
        softcore=True,
        sc_mode="rt",
        rt=rt,
    )
    config.write(str(path), name="config.yaml")

    components = Components(
        molecule_type="protein",
        nmol=1,
        fresidues=str(data / "residues_CALVADOS2.csv"),
        ffasta=str(data / "fastalib.fasta"),
    )
    components.add(name="R", restraint=False, charge_termini="none")
    components.add(name="D", restraint=False, charge_termini="none")
    components.write(str(path), name="components.yaml")

    sim.run(path=str(path), fconfig="config.yaml", fcomponents="components.yaml")
    return path, sysname


@pytest.mark.parametrize("rt", [0.8, 1.15])
def test_rt_softcore_potentials_match_analytical_openmm_energies(tmp_path, rt):
    path, sysname = make_two_bead_softcore_system(tmp_path, rt)

    residues = pd.read_csv(Path.cwd() / "tests" / "data" / "residues_CALVADOS2.csv", index_col=0)
    sigma = 0.5 * (residues.loc["R", "sigmas"] + residues.loc["D", "sigmas"])
    lam = 0.5 * (residues.loc["R", "lambdas"] + residues.loc["D", "lambdas"])
    q1 = float(residues.loc["R", "q"])
    q2 = float(residues.loc["D", "q"])

    temp = 293.15
    ionic = 0.15
    eps_lj = 0.8368
    cutoff_lj = 2.0
    cutoff_yu = 4.0
    rmin = 2 ** (1 / 6) * sigma
    rt_eff = min(rt * sigma, rmin - 1e-8)
    distances = np.array([
        0.85 * rt_eff,
        0.5 * (rt_eff + rmin),
        1.1 * rmin,
        1.5,
    ])

    with open(path / f"{sysname}.xml", "r", encoding="utf-8") as handle:
        system = openmm.XmlSerializer.deserialize(handle.read())

    integrator = openmm.openmm.LangevinMiddleIntegrator(
        temp * unit.kelvin,
        0.01 / unit.picosecond,
        0.01 * unit.picosecond,
    )
    context = openmm.Context(system, integrator, openmm.Platform.getPlatformByName("Reference"))
    context.setPeriodicBoxVectors(*system.getDefaultPeriodicBoxVectors())

    observed_ah = []
    observed_yu = []
    for r in distances:
        context.setPositions([[0.0, 0.0, 0.0], [float(r), 0.0, 0.0]] * unit.nanometer)
        observed_ah.append(
            context.getState(getEnergy=True, groups={0})
            .getPotentialEnergy()
            .value_in_unit(unit.kilojoules_per_mole)
        )
        observed_yu.append(
            context.getState(getEnergy=True, groups={1})
            .getPotentialEnergy()
            .value_in_unit(unit.kilojoules_per_mole)
        )

    del context, integrator

    expected_ah = ah_rt_exact(distances, eps=eps_lj, sig=sigma, lam=lam, rc=cutoff_lj, rt_dimless=rt)
    expected_yu = dh_rt_exact(
        distances,
        qi=q1,
        qj=q2,
        temp=temp,
        ionic=ionic,
        rc=cutoff_yu,
        rt_dimless=rt,
        sig=sigma,
    )

    assert np.allclose(observed_ah, expected_ah, rtol=1e-6, atol=1e-6)
    assert np.allclose(observed_yu, expected_yu, rtol=1e-6, atol=1e-6)
