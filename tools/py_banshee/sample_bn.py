# -*- coding: utf-8 -*-
"""
Py_BANSHEE
Authors: Paul Koot, Miguel Angel Mendoza-Lugo, Dominik Paprotny,
         Elisa Ragno, Oswaldo Morales-Nápoles, Daniël Worm

E-mail:  m.a.mendozalugo@tudelft.nl, paulkoot6@gmail.com & O.MoralesNapoles@tudelft.nl

"""
import numpy as np
from scipy.interpolate import interp1d
from py_banshee.prediction import ecdf, make_dist
from scipy.stats import norm
import pandas as pd
from typing import Any


def generate_samples(
    r: np.ndarray,
    n: int,
    names: list[str],
    data: pd.DataFrame,
    empirical_data: bool = True,
    distributions: list[str] | None = None,
    parameters: list[list[float] | tuple[float, ...]] | None = None,
) -> pd.DataFrame:
    """
    Compute samples from the NPBN.

    Parameters
    ----------
    r : np.ndarray
        Rank-correlation matrix.
    n : int
        Number of samples to generate.
    names : list[str]
        Names of the nodes.
    data : pandas.DataFrame
        Data used to quantify the NPBN when ``empirical_data`` is ``True``.
    empirical_data : bool
        If ``True``, use empirical marginals from ``data``. If ``False``,
        use the parametric distributions specified below.
    distributions : list[str] | None
        Distribution names for each node when ``empirical_data`` is ``False``.
    parameters : list[list[float] | tuple[float, ...]] | None
        Distribution parameters for each node when ``empirical_data`` is ``False``.

    Returns
    -------
    pandas.DataFrame
        Generated samples.
    """
    distributions = [] if distributions is None else distributions
    parameters = [] if parameters is None else parameters

    d = r.shape[0]

    if empirical_data:
        y = [ecdf(data.iloc[:, i].dropna())[0] for i in range(d)]
        x = [ecdf(data.iloc[:, i].dropna())[1] for i in range(d)]
    else:
        dists, params = make_dist(distributions, parameters)
        rand_val = [pd.Series(dists[i].rvs(*params[i], n)) for i in range(d)]
        y = [ecdf(rand_val[i])[0] for i in range(d)]
        x = [ecdf(rand_val[i])[1] for i in range(d)]

    uniform_samples = norm.cdf(np.random.multivariate_normal(np.zeros(d), r, n))
    interpolators = np.array([interp1d(y[z], x[z], kind='nearest') for z in range(d)])
    samples = np.array([interpolators[i](uniform_samples[:, i]) for i in range(d)]).transpose()
    samples = pd.DataFrame(samples, columns=names)

    return samples


def sample_based_conditioning(
    data: pd.DataFrame,
    condition_nodes: list[int],
    lower_bound_upper_bound: list[list[float] | tuple[float, float]],
    **legacy_kwargs: Any,
) -> pd.DataFrame:
    """
    Compute samples that satisfy explicit conditioning bounds.

    Parameters
    ----------
    data : pandas.DataFrame
        Empirical data or generated samples
    condition_nodes : list[int]
        Node indices to condition on.
    lower_bound_upper_bound : list[list[float] | tuple[float, float]]
        Lower and upper bound for each conditioned node, for example
        ``[[50, 100], [850, 1250]]``.

    Returns
    -------
    pandas.DataFrame
        Samples that satisfy all specified bounds.
    """
    if 'LowerBound_UpperBound' in legacy_kwargs:
        lower_bound_upper_bound = legacy_kwargs.pop('LowerBound_UpperBound')
    if legacy_kwargs:
        unexpected_args = ', '.join(sorted(legacy_kwargs))
        raise TypeError(f'Unexpected keyword arguments: {unexpected_args}')

    data_cond = data.iloc[:, condition_nodes]  # conditionalized variables

    # finding the observations between LowerBound_UpperBound (lb-ub)
    def data_between(values: list[float], bounds: list[float] | tuple[float, float]) -> list[int]:
        idx = []
        for i in range(len(values)):
            if values[i] >= bounds[0] and values[i] <= bounds[1]:
                idx.append(i)
        return idx

    def intersection(*lists: list[int]) -> set[int]:
        return set(lists[0]).intersection(*lists[1:])

    # index of the observations between lb-ub
    idx = [data_between(data_cond.iloc[:, i].tolist(), lower_bound_upper_bound[i]) for i in range(data_cond.shape[1])]
    # index that have all conditions
    idx_intersec = list(intersection(*idx))
    # sample base conditioning
    sample_bc = data.iloc[idx_intersec, :].reset_index(drop=True)

    return sample_bc
