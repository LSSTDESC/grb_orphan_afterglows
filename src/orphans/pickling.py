"""Pickle module
"""
# This module automates the creation, simulation, storage,
# and Rubin‑Observatory‑like pseudo‑observation of large ensembles of GRB
# afterglow models, providing reusable binary artifacts for downstream
# analysis such as detection‑efficiency studies or pipeline testing.

import math

# sys.path.append('/pbs/home/m/mmasson/lsst/rubin_sim')
import os
import pickle
import sqlite3
import warnings

import afterglowpy as grb  # noqa: F401
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
try:
    from astropy.cosmology import Planck18 as cosmo
except ImportError:  # pragma: no cover
    cosmo = None  # type: ignore
from astropy.time import TimeDelta
try:
    from rubin_sim.data import get_baseline  # pylint: disable=import-error
except ImportError:  # pragma: no cover
    get_baseline = None  # type: ignore

# from photUtils.Bandpass import Bandpass
# from photUtils.Sed import Sed
# from data import get_baseline
try:
    from rubin_sim.photUtils.Bandpass import Bandpass
except ImportError:  # pragma: no cover
    Bandpass = None  # type: ignore
from scipy.integrate import simpson
from scipy.stats import rv_continuous
from tqdm import tqdm

# sys.path.append('/pbs/home/m/mmasson/lsst/orphans/orphans')
from orphans.tools import ObsTime, galactic_extinction, time_coord
from orphans.tools_rubin_sim import GRBObsTime, compute_mags, df_obs, real_obs


# --- Redshift sampling (arXiv:1607.07875) -----------------------------------


def _redshift_pdf(x):
    """Differential GRB redshift kernel from arXiv:1607.07875 (unnormalized)."""
    return (1 + 3.1 * x) / (1 + (x / 2.5) ** 3)


class _RedshiftDistribution(rv_continuous):
    """GRB redshift distribution, normalized by :func:`sample_redshifts`."""

    def _pdf(self, x, const):
        return (1.0 / const) * _redshift_pdf(x)


def sample_redshifts(n, z_max, z_min=0.001):
    """Draw ``n`` GRB redshifts on [z_min, z_max] (arXiv:1607.07875 PDF).

    Parameters
    ----------
    n : int
        Number of samples.
    z_max : float
        Upper bound of the redshift range.
    z_min : float
        Lower bound of the sampling range (default 0.001).

    Returns
    -------
    numpy.ndarray
        Array of ``n`` sampled redshifts.
    """
    z_range = np.linspace(z_min, z_max, 100)
    dist = _RedshiftDistribution(name="redshift_distribution", a=z_min)
    norm_constant = simpson(_redshift_pdf(z_range), x=z_range)
    return dist.rvs(const=norm_constant, size=n)


def generate_configs(
    n: int,
    pop_type: str = "realistic",
    grb_type: str = "short",
    spec_type: int = 0,
    b: int = 4,
    p: float = 2.2,
    epsilon_e: float = 0.1,
    epsilon_b: float = 0.01,
    xi_n: float = 1.0,
    filename: str | None = None,
) -> None:
    # Backward‑compatible aliases for the original variable names used in the body
    N = n
    popType = pop_type
    grbType = grb_type
    specType = spec_type
    epsilon_B = epsilon_b
    xi_N = xi_n
    """Generate and save configurations.

    Parameters:
        n (int): Number of configurations.
        pop_type (str): "realistic" or "boosted" population type (short GRBs).
        grb_type (str): "short" or "long".
        spec_type (int): Emission spectrum type (0 or 1).
        filename (str|None): Output pickle filename.
    Returns:
        None (writes to file).
    """

    Z = {
        "jetType": grb.jet.PowerLaw,  # Jet Type
        "specType": specType,  # Emission Spectrum
        "b": b,  # Power Law index
        "thetaObs": 0.2,  # Viewing angle in radians
        "E0": 1.0e51,  # Isotropic-equivalent energy in erg
        "thetaWing": 0.15,  # Truncation angle in radians
        "thetaCore": 0.05,  # Half-opening angle in radians
        "n0": 0.1,  # Circumburst density in cm^{-3}
        "p": p,  # Electron energy distribution index
        "epsilon_e": epsilon_e,  # epsilon_e
        "epsilon_B": epsilon_B,  # epsilon_B
        "xi_N": xi_N,  # Fraction of electrons accelerated
        "d_L": 1.0e28,  # Luminosity distance in cm
        "z": 0.5,
    }  # Redshift

    if grb_type == "short":
        if filename is None:
            file = open("../data/simulations/configs_" + str(N) + ".pkl", "wb")
        else:
            file = open(f"{filename}.pkl", "wb")

        # redshift in the limits of GW detectors
        z_samples = sample_redshifts(N, z_max=0.1)

        all_dico = []

        for i in tqdm(range(N)):
            # Z['thetaObs'] = np.random.uniform(0, np.pi/2)
            Z["thetaObs"] = np.arccos(np.random.uniform(0, 1))

            if pop_type == "realistic":
                E = np.random.normal(51, 1)
            elif pop_type == "boosted":
                E = np.random.uniform(53, 55)

            Z["E0"] = 1.0 * 10**E
            Z["n0"] = 1.0 * 10 ** (-np.random.uniform(-1, 2))
            Z["z"] = z_samples[i]
            Z["d_L"] = cosmo.luminosity_distance(Z["z"]).value * 3.08e24

            Z["thetaCore"] = math.radians(np.random.lognormal(1.8, 0.5))
            Z["thetaWing"] = math.radians(np.random.lognormal(1.8, 0.5))

            while Z["thetaWing"] > np.pi / 2 or Z["thetaWing"] < Z["thetaCore"]:
                Z["thetaWing"] = math.radians(np.random.lognormal(1.8, 0.5))

            all_dico.append(Z.copy())

        pickle.dump(all_dico, file)

        file.close()

    elif grbType == "long":
        if filename is None:
            file = open("../data/simulations/configs_" + str(N) + ".pkl", "wb")
        else:
            file = open(f"{filename}.pkl", "wb")

        # redshift ~ SFR
        z_samples = sample_redshifts(N, z_max=10)

        all_dico = []

        for i in tqdm(range(N)):
            # Z['thetaObs'] = np.random.uniform(0, np.pi/2)
            Z["thetaObs"] = np.arccos(np.random.uniform(0, 1))

            E = np.random.normal(53, 0.5)

            Z["E0"] = 1.0 * 10**E
            Z["n0"] = 1.0 * 10 ** (np.random.uniform(0.0, 2))

            Z["z"] = z_samples[i]
            # Z['z'] = np.random.normal(1, 1)
            # while Z['z'] < 0.:
            # Z['z'] = np.random.normal(1, 1)
            Z["d_L"] = cosmo.luminosity_distance(Z["z"]).value * 3.08e24

            Z["thetaCore"] = math.radians(np.random.lognormal(1.8, 0.5))
            Z["thetaWing"] = math.radians(np.random.lognormal(1.8, 0.5))

            while Z["thetaWing"] > np.pi / 2 or Z["thetaWing"] < Z["thetaCore"]:
                # Z['thetaCore'] = math.radians(np.random.lognormal(1.8, 0.5))
                Z["thetaWing"] = math.radians(np.random.lognormal(1.8, 0.5))

            all_dico.append(Z.copy())

        pickle.dump(all_dico, file)

        file.close()


def old_generate_configs(
    N,
    pop_type="realistic",
    type="short",
    specType=0,
    b=4,
    p=2.2,
    epsilon_e=0.1,
    epsilon_B=0.01,
    xi_N=1.0,
    filename=None,
):
    """[OLD VERSION] Generate and save configurations.

    Parameters:
        N (int): Number of configurations.
        pop_type (str): 'realistic' or 'boosted' population.
        grb_type (str): 'short' or 'long'.
        specType (int): Emission spectrum type.
        filename (str|None): Output file name.
    Returns:
        None (writes to files).
    """

    Z = {
        "jetType": grb.jet.PowerLaw,  # Jet Type
        "specType": specType,  # Emission Spectrum
        "b": b,  # Power Law index
        "thetaObs": 0.2,  # Viewing angle in radians
        "E0": 1.0e51,  # Isotropic-equivalent energy in erg
        "thetaWing": 0.15,  # Truncation angle in radians
        "thetaCore": 0.05,  # Half-opening angle in radians
        "n0": 0.1,  # Circumburst density in cm^{-3}
        "p": p,  # Electron energy distribution index
        "epsilon_e": epsilon_e,  # epsilon_e
        "epsilon_B": epsilon_B,  # epsilon_B
        "xi_N": xi_N,  # Fraction of electrons accelerated
        "d_L": 1.0e28,  # Luminosity distance in cm
        "z": 0.5,
    }  # Redshift

    if filename is None:
        file1 = open("../data/simulations/configs_005_" + str(N) + ".pkl", "wb")
        file2 = open("../data/simulations/configs_015_" + str(N) + ".pkl", "wb")
    else:
        file1 = open(f"{filename}_005_{N}.pkl", "wb")
        file2 = open(f"{filename}_015_{N}.pkl", "wb")

    warnings.warn(
        "old_generate_configs is deprecated, use generate_configs instead.",
        DeprecationWarning,
        stacklevel=2,
    )

    z_samples = sample_redshifts(N, z_max=0.1)

    all_dico_005 = []
    all_dico_015 = []

    for i in tqdm(range(N)):
        # Z['thetaObs'] = np.random.uniform(0, np.pi/2)
        Z["thetaObs"] = np.arccos(np.random.uniform(0, 1))

        if pop_type == "realistic":
            E = np.random.normal(51, 1)
        elif pop_type == "boosted":
            E = np.random.uniform(53, 55)

        Z["E0"] = 1.0 * 10**E
        Z["n0"] = 1.0 * 10 ** (-np.random.uniform(-1, 2))
        Z["z"] = z_samples[i]
        Z["d_L"] = cosmo.luminosity_distance(Z["z"]).value * 3.08e24

        Z["thetaCore"] = 0.05
        Z["thetaWing"] = math.radians(np.exp(np.random.normal(1.94, 0.5)))

        while Z["thetaWing"] < Z["thetaCore"]:
            Z["thetaWing"] = math.radians(np.exp(np.random.normal(1.94, 0.5)))
        all_dico_005.append(Z.copy())

        Z["thetaCore"] = 0.15

        while Z["thetaWing"] < Z["thetaCore"]:
            Z["thetaWing"] = math.radians(np.exp(np.random.normal(1.94, 0.5)))
        all_dico_015.append(Z.copy())

    pickle.dump(all_dico_005, file1)
    pickle.dump(all_dico_015, file2)

    file1.close()
    file2.close()


def calculate_results(
    N, t, freq=5.0e14, jetType="PL", filename_in=None, filename_out=None
):
    """Calculate and save some results from the configurations

    :param N: number of configurations
    :param t: time for which you want to calculate the light curve
    :param thetaC: value of thetaCore you want to study the afterglow ('005' for 0.05 radians or
    '015' for 0.15 radians)
    :param nu: value of the frequency of the observer in Hertz.
    Default is 5.0e14 Hz corresponding to the r filter
    :param jetType: type of simulated jet ('PL' for Power-Law, 'G' for Gaussian and 'TH' for Top-Hat). Default value is 'PL'

    :return: 1 Pickle file of results from the configurations for the chosen value of thetaCore
    """

    if filename_out == None:
        # file = open('../data/simulations/simulations_' + jetType + '_' + str(thetaC) + '_' + str(N) + '.pkl', 'wb')
        file = open(
            "../data/simulations/simulations_" + jetType + "_" + str(N) + ".pkl", "wb"
        )
    else:
        file = open(f"{filename_out}.pkl", "wb")

    if filename_in == None:
        # file_open = open('../data/simulations/configs_' + str(thetaC) + '_' + str(N) + '.pkl', 'rb')
        file_open = open("../data/simulations/configs_" + str(N) + ".pkl", "rb")
    else:
        file_open = open(f"{filename_in}.pkl", "rb")

    configs_open = pickle.load(file_open)

    Z_results = {
        "jetType": -1,  # Jet Type
        "config": {},  # Dictionary Z
        "time": [],  # Time
        "lc": [],  # Flux
        "t_obs": 0,  # Observability duration in days
        "mag_min": 0,  # Minimum magnitude of the afterglow
        "axis": "on",  # On-axis or Off-axis
        "observable": "no",  # Observability of the afterglow : no or yes for >4. or >7. in days
        "F_gamma": "0",
    }  # Flux of photons above 30 MeV in ph/cm2/s

    all_Z_results = []
    dt = []

    for i in tqdm(range(len(configs_open))):
        nu = np.empty(t.shape)
        nu[:] = freq

        Z = configs_open[i]

        if jetType == "PL":
            Z["jetType"] = grb.jet.PowerLaw
            Z_results["jetType"] = "PowerLaw"
        elif jetType == "G":
            Z["jetType"] = grb.jet.Gaussian
            Z_results["jetType"] = "Gaussian"
        elif jetType == "TH":
            Z["jetType"] = grb.jet.TopHat
            Z_results["jetType"] = "TopHat"

        fnu = grb.fluxDensity(t, nu, **Z)
        mag = -2.5 * np.log10(fnu * 1.0e-26) - 48.6
        dt.append(ObsTime(t, mag))

        Z_results["config"] = Z
        Z_results["time"] = t * grb.sec2day
        Z_results["lc"] = fnu
        Z_results["t_obs"] = dt[i]
        Z_results["mag_min"] = min(mag)

        # if Z['thetaWing'] < Z['thetaObs']:
        if Z["thetaCore"] < Z["thetaObs"]:
            Z_results["axis"] = "off"
        else:
            Z_results["axis"] = "on"

        if dt[i] < 4.0:
            Z_results["observable"] = "no"
        elif dt[i] >= 4.0:
            Z_results["observable"] = "> 4 days"
            if dt[i] >= 7.0:
                Z_results["observable"] = "> 7 days"

        imax = np.where(mag == min(mag))
        t_max = t[imax[0]]

        if len(t_max) == 1:
            # Range of LAT
            nua = 1.0e8 * 1.6e-19 / 6.62e-34  # 10^5 keV
            nub = 5.0e10 * 1.6e-19 / 6.62e-34  # 5 x 10^ keV

            nu_lat = np.geomspace(nua, nub, num=100)
            Fnu_max = grb.fluxDensity(t_max, nu_lat, **Z)  # Flux en mJy

            delta_nu = nub - nua

            Nnu = []  # Flux calculated with wavelength
            for i in range(len(nu_lat)):
                Nnu.append(Fnu_max[i] * 10**-29 / (nu_lat[i] * 6.62e-34))

            Z_results["F_gamma"] = sum(Nnu) * delta_nu / 10**4  # Flux in photon/cm2/s

        else:
            Z_results["F_gamma"] = 0

        all_Z_results.append(Z_results.copy())

    pickle.dump(all_Z_results, file)

    file_open.close()
    file.close()


def open_results(N, jetType="PL", filename=None):
    """Shows results from the configurations

    :param N: number of configurations
    :param thetaC: value of thetaCore you want to study the afterglow ('005' for 0.05 radians or
    '015' for 0.15 radians)
    :param jetType: type of simulated jet ('PL' for Power-Law, 'G' for Gaussian and 'TH' for Top-Hat). Default value is 'PL'

    :return: a Panda Dataframe containing the results from the configurations for the chosen value of thetaCore
    """

    if filename is None:
        # file_open = open('../data/simulations/simulations_' + jetType + '_' + str(thetaC) + '_' + str(N) + '.pkl', 'rb')
        file_open = open(
            "../data/simulations/simulations_" + jetType + "_" + str(N) + ".pkl", "rb"
        )
    else:
        file_open = open(f"{filename}.pkl", "rb")

    configs_open = pickle.load(file_open)
    file_open.close()

    return pd.DataFrame(configs_open)


def generate_pseudo_obs(
    N,
    path_data,
    path_dustmaps,
    axis="off",
    jetType="PL",
    filename_in=None,
    filename_out=None,
    extinction=True,
):
    """Generate and save pseudo-observations of the lights curves

    :param N: number of configurations
    :param jetType: type of simulated jet ('PL' for Power-Law, 'G' for Gaussian and 'TH' for Top-Hat). Default value is 'PL'
    :param extinction: whether you want to take into account the galactic extinction or not. Takes the values 'True' or 'False', default is 'True'

    :return: 1 Pickle file containing a dictionary for each config with the configuration, the GRB coordinates and observation date, the observed magnitude, the   limiting magnitude at the observation time and the filter used at the moment of the detection
    """

    # Load the Rubin baseline survey and LSST throughput curves (once)
    df = _load_baseline_observations()
    lsst = _load_lsst_throughputs(path_data)

    if filename_in is None:
        # file_open = open('../data/simulations/simulations_' + jetType + '_' + str(thetaC) + '_' + str(N) + '.pkl', 'rb')
        file_open = open(
            "../data/simulations/simulations_" + jetType + "_" + str(N) + ".pkl", "rb"
        )
    else:
        file_open = open(f"{filename_in}.pkl", "rb")
    configs_open = pickle.load(file_open)
    file_open.close()

    configs = pd.DataFrame(configs_open)
    configs = configs[(configs["axis"] == axis) & (configs["t_obs"] > 7.0)]
    # configs = configs[configs['mag_min']<22]

    if filename_out is None:
        # file = open('../data/pseudo_obs/pseudo_obs_' + jetType + '_' + str(thetaC) + '_' + str(N) + '.pkl', 'wb')
        file = open(
            "../data/pseudo_obs/pseudo_obs_" + jetType + "_" + str(N) + ".pkl", "wb"
        )
    else:
        file = open(f"{filename_out}.pkl", "wb")

    all_LC = []

    for config in tqdm(configs["config"]):
        lc = _pseudo_obs_for_config(config, df, lsst, path_dustmaps, extinction)
        all_LC.append(0 if lc is None else lc)

    pickle.dump(all_LC, file)
    file.close()


def _load_baseline_observations():
    """Load the Rubin baseline observation table.

    Returns
    -------
    pandas.DataFrame
        The ``observations`` table of the Rubin baseline survey.
    """
    if get_baseline is None:  # pragma: no cover
        raise ImportError("rubin_sim is required to load the baseline survey")
    # or replace with any local file you want to use
    baseline_db = get_baseline()
    print(baseline_db)
    conn = sqlite3.connect(baseline_db)

    # In the near future, 'summaryallprops' will be replaced with 'observations'
    df = pd.read_sql("select * from observations;", conn)
    conn.close()
    return df


_LSST_FILTERS = ["u", "g", "r", "i", "z", "y"]


def _load_lsst_throughputs(path_data):
    """Read the LSST baseline throughput curves into ``Bandpass`` objects.

    Parameters
    ----------
    path_data : str
        Path to the rubin_sim data directory (e.g. ``$RUBIN_SIM_DATA``).

    Returns
    -------
    dict
        Mapping of filter name (``'u'``, ``'g'``, ...) to ``Bandpass``.
    """
    fdir = os.path.join(path_data, "throughputs", "baseline")
    lsst = {}
    for filt in _LSST_FILTERS:
        lsst[filt] = Bandpass()
        lsst[filt].readThroughput(os.path.join(fdir, f"total_{filt}.dat"))
    return lsst


def _apply_extinction(mags, colors, a_lambda):
    """Add Galactic extinction to magnitudes per photometric filter color.

    Parameters
    ----------
    mags : list
        Magnitudes without extinction.
    colors : list
        Matplotlib colors produced from :data:`_LSST_FILTERS` (u->b, g->c, ...).
    a_lambda : tuple
        Extinction values (a_u, a_g, a_r, a_i, a_z, a_y) in magnitudes.

    Returns
    -------
    list
        Magnitudes with Galactic extinction applied.
    """
    a_map = {
        "b": a_lambda[0],  # u band
        "c": a_lambda[1],  # g band
        "g": a_lambda[2],  # r band
        "orange": a_lambda[3],  # i band
        "r": a_lambda[4],  # z band
    }
    return [m + a_map.get(color, a_lambda[5]) for m, color in zip(mags, colors)]


def _pseudo_obs_for_config(config, df, lsst, path_dustmaps, extinction=True):
    """Build the pseudo-observation dictionary for a single GRB configuration.

    This is the shared core of :func:`generate_pseudo_obs` and
    :func:`generate_one_pseudo_obs`.

    Parameters
    ----------
    config : dict
        Afterglowpy-compatible GRB configuration.
    df : pandas.DataFrame
        Baseline survey observations (:func:`_load_baseline_observations`).
    lsst : dict
        LSST bandpasses (:func:`_load_lsst_throughputs`).
    path_dustmaps : str
        Path to the galactic-extinction conversion table.
    extinction : bool
        Apply Galactic extinction. Default True.

    Returns
    -------
    dict or None
        The pseudo-observation dictionary, or ``None`` if the GRB is not
        present in any Rubin observation within +/- 1.7 degrees of its position.
    """
    # dictionary containing all the GRB information
    LC = {
        "config": config,  # Dictionary Z
        "grb_time": 0,  # GRB observation date
        "grb_coord": 0,  # GRB ra/dec coordinates
        "time": [],  # Time of each detection
        "mags": [],  # Magnitude of the detection
        "filt": [],  # Filter used at the moment of the detection
        "mags_lim": [],  # Limiting magnitude of the detection at the observation time
        "mags_err": [],
    }  # Error on the magnitude

    # Time in mjd and ra/dec coordinates of the GRB
    grb_time, grb_coord = time_coord()

    # Observe t_before days before and t_after days after
    t_before = TimeDelta(20, format="jd")
    t_after = TimeDelta(365, format="jd")
    obs_start = grb_time - t_before
    obs_end = grb_time + t_after

    # Get time span
    df_time = df[
        (df["observationStartMJD"] > obs_start.mjd)
        & (df["observationStartMJD"] < obs_end.mjd)
    ]

    # Angular separation with SkyCoord.separation
    # Rubin FOV is 47 square degree for a 3.5-degree diameter, hence 1.7 deg separation radius.
    df_time["Separation"] = (
        SkyCoord(df_time["fieldRA"], df_time["fieldDec"], unit="deg")
        .separation(grb_coord)
        .degree
    )
    df_sky = df_time[df_time["Separation"] < 1.7]

    time_bins = GRBObsTime(df_sky, grb_time)

    obs_list = df_obs(config, df_sky, time_bins, lsst)

    a_lambda = galactic_extinction(grb_coord, path_dustmaps)

    # If there is no observation, there is nothing to record
    if len(obs_list) == 0:
        return None

    obs_df = pd.concat(obs_list)

    obs_df["observationId"] = df_sky["observationId"]

    x_times, y_mags_without_ext, z_colors, mags_lim, mags_err = real_obs(
        obs_df, df_sky, time_bins, grb_time, lsst
    )

    if extinction:
        LC["mags"] = _apply_extinction(y_mags_without_ext, z_colors, a_lambda)
    else:
        LC["mags"] = y_mags_without_ext

    LC["config"] = config
    LC["grb_time"] = grb_time.isot
    LC["grb_coord"] = grb_coord.to_string("hmsdms")
    LC["time"] = x_times
    LC["filt"] = z_colors
    LC["mags_lim"] = mags_lim
    LC["mags_err"] = list(np.array(mags_err)[:, 0, 0])

    return LC


def generate_one_pseudo_obs(config, path_data, path_dustmaps, extinction=True):
    """Generate one pseudo-observation of the light curve for a given configuration

    :param config: configuration in a dictionary
    :param path_data: path of the rubin_sim data directory
    :param path_dustmaps: path of the galactic-extinction conversion table
    :param extinction: whether you want to take into account the galactic extinction or not. Takes the values 'True' or 'False', default is 'True'

    :return: a dictionary for each config with the configuration, the GRB coordinates and observation date, the observed magnitude, the limiting magnitude at the observation time and the filter used at the moment of the detection
    """

    df = _load_baseline_observations()
    lsst = _load_lsst_throughputs(path_data)

    print(config)

    lc = _pseudo_obs_for_config(config, df, lsst, path_dustmaps, extinction)
    if lc is None:
        return "no observation"
    return lc
