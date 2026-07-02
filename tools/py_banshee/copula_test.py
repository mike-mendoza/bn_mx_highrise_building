# -*- coding: utf-8 -*-
"""
Py_BANSHEE
Authors: Paul Koot, Miguel Angel Mendoza-Lugo, Dominik Paprotny,
         Elisa Ragno, Oswaldo Morales-Nápoles, Daniël Worm

E-mail:  m.a.mendozalugo@tudelft.nl, paulkoot6@gmail.com & O.MoralesNapoles@tudelft.nl
"""
import math
import numpy as np
import scipy as sc
import pandas as pd
from py_banshee._matplotlib_backend import configure_matplotlib_backend
configure_matplotlib_backend()
from matplotlib import pyplot as plt
from itertools import combinations


def cvm_statistic(
    data: pd.DataFrame,
    names: list[str],
    plot: bool = False,
    fig_name: str = '',
    save_plot: bool = True,
) -> pd.DataFrame:
    """
    Calculate pairwise copula goodness-of-fit statistics.

    Parameters
    ----------
    data : pandas.DataFrame
        Data to test. Each column is one variable.
    names : list[str]
        Variable names used in the optional plot.
    plot : bool
        If ``True``, create a summary plot.
    fig_name : str
        Name suffix for the saved figure.
    save_plot : bool
        If ``True``, save the plot as a PNG file.

    Returns
    -------
    pd.DataFrame
        Pairwise statistics with variable names, rank correlation, and
        Cramer-von Mises scores for the tested copula families.
    """

    # Reading the number of variables
    n_variables = data.shape[1]

    # Calculating the number of combinations and an index for looping
    k = 2  # size of a group
    # Number of Combinations
    #Nk = int(np.math.factorial(N) / (np.math.factorial(N - k) * np.math.factorial(k)))
    n_combinations = int(math.factorial(n_variables) / (math.factorial(n_variables - k) * math.factorial(k)))
    pair_indices = combinations(range(n_variables), k)
    statistics_matrix = np.empty((n_combinations, 7))
    statistics_matrix[:] = np.nan

    # Calculate an unconditional rank correlation matrix
    data_without_nan = data.dropna()
    rank_correlation = sc.stats.spearmanr(data_without_nan)[0]
    if n_variables == 2 and np.ndim(rank_correlation) == 0:
        rank_correlation = np.array([[1.0, rank_correlation], [rank_correlation, 1.0]])
    combination_index = 0
    # Calculating the CvM statistics per each pair and copula type
    variable_names = []
    for pair in list(pair_indices):
        # Selecting variables for the pair
        variable_pair = data.iloc[:, [pair[0], pair[1]]]
        variable_names.append(variable_pair.columns.tolist())
        # Storing the numbers of the variables in the pair
        statistics_matrix[combination_index, 0] = pair[0]
        statistics_matrix[combination_index, 1] = pair[1]
        # Computing rank correlation between variables
        statistics_matrix[combination_index, 2] = rank_correlation[pair[0], pair[1]]
        # Compute shared pairwise preprocessing once, then evaluate each family.
        pair_statistics = cvm_pair(variable_pair)
        statistics_matrix[combination_index, 3] = pair_statistics['Clayton']
        statistics_matrix[combination_index, 4] = pair_statistics['Frank']
        statistics_matrix[combination_index, 5] = pair_statistics['Gaussian']
        statistics_matrix[combination_index, 6] = pair_statistics['Gumbel']
        combination_index += 1
    

    # Build the output DataFrame column-wise to avoid mixed string/float casting.
    statistics_df = pd.DataFrame({
        'Var1': [pair[0] for pair in variable_names],
        'Var2': [pair[1] for pair in variable_names],
        'r': statistics_matrix[:, 2],
        'Clayton': statistics_matrix[:, 3],
        'Frank': statistics_matrix[:, 4],
        'Gaussian': statistics_matrix[:, 5],
        'Gumbel': statistics_matrix[:, 6],
    })
                     
    if plot:
        fig, ax = plt.subplots(
            figsize=(12, 12),
            sharex=False,
            sharey=False,
            ncols=n_variables - 1,
            nrows=n_variables - 1,
            squeeze=False,
        )
        x = np.arange(4)
        labels = ['Cla', 'Fra', 'Gau', 'Gum']
        colors = ['#1f77b4', '#1f77b4', '#BFE5D9', '#1f77b4']
        count = 0
        if n_variables <= 12:
            for i in range(n_variables - 1):
                for j in range(n_variables - 1):
                    if i > j:
                        ax[i, j].axis('off')
                    else:
                        ax[i, j].bar(x, statistics_matrix[count, 3:7], color=colors)
                        ax[i, j].yaxis.set_label_position("right")
                        ax[i, j].set_xticks(x)
                        ax[i, j].set_xticklabels(labels, rotation=90)
                        if i == 0:
                            ax[i, j].set_title(names[int(statistics_matrix[count, 1])])
                        ax[i, n_variables - 2].set_ylabel(names[int(statistics_matrix[count, 0])], fontsize='large',
                                                          rotation='horizontal', ha='left', va="center")
                        count += 1
                        
        else:                
            for i in range(n_variables - 1):
                for j in range(n_variables - 1):
                    if i > j:
                        ax[i, j].axis('off')
                    else:
                        ax[i, j].bar(x, statistics_matrix[count, 3:7], color=colors)
                        ax[i, j].yaxis.set_label_position("right")
                        ax[i, j].tick_params(axis='x',bottom=False,labelbottom=False)
                        ax[i, j].tick_params(axis='y',left=False,labelleft=False)
                        if i == 0:
                            ax[i, j].set_title(names[int(statistics_matrix[count, 1])], rotation=30)
                            
                        if i == j:
                            ax[i, j].set_xticks(x)
                            ax[i, j].set_xticklabels(labels, rotation=90)
                            ax[i, j].tick_params(axis='x',bottom=True,labelbottom=True)
                        ax[i, n_variables - 2].set_ylabel(names[int(statistics_matrix[count, 0])], fontsize='large',
                                                          rotation='horizontal', ha='left', va="center")
                        count += 1
                        
                        
        if save_plot:
            plt.savefig('cvm_statistics_{}.png'.format(fig_name), dpi=220, bbox_inches='tight')
        plt.show()

    return statistics_df


def cvm_pair(observations: pd.DataFrame) -> dict[str, float]:
    """
    Calculate the Cramer-von Mises statistic for all supported families.

    Parameters
    ----------
    observations : pandas.DataFrame
        Two-column DataFrame of observations.

    Returns
    -------
    dict[str, float]
        Cramer-von Mises statistic per copula family.
    """

    empirical_base, empirical_rotated, base_uniform, rotated_uniform, pearson_r = _prepare_copula_inputs(observations)

    statistics = {}
    for family in ['Clayton', 'Frank', 'Gaussian', 'Gumbel']:
        use_rotated = family in ['Clayton', 'Gumbel'] and pearson_r < 0
        uniform_observations = rotated_uniform if use_rotated else base_uniform
        empirical_cdf = empirical_rotated if use_rotated else empirical_base
        theoretical_cdf = copulafit(family, uniform_observations)
        statistics[family] = float(np.sum((empirical_cdf - theoretical_cdf) ** 2))

    return statistics


# -------------------------------------------------------------------------
# AUXILIARY FUNCTIONS
# -------------------------------------------------------------------------
#
# --------------------------------------------------------------------------
# 1 - Calculating the Cramer-von Mises statistic M
# --------------------------------------------------------------------------
def cvm(observations: pd.DataFrame, family: str) -> float:
    """
    Calculate the Cramer-von Mises statistic for a bivariate copula fit.

    Parameters
    ----------
    observations : pandas.DataFrame
        Two-column DataFrame of observations.
    family : str
        Copula family name: ``'Gaussian'``, ``'Frank'``, ``'Clayton'``,
        or ``'Gumbel'``.

    Returns
    -------
    float
        Cramer-von Mises statistic value.
    """
    empirical_base, empirical_rotated, base_uniform, rotated_uniform, pearson_r = _prepare_copula_inputs(observations)

    use_rotated = family in ['Clayton', 'Gumbel'] and pearson_r < 0
    uniform_observations = rotated_uniform if use_rotated else base_uniform
    empirical_cdf = empirical_rotated if use_rotated else empirical_base

    try:
        theoretical_cdf = copulafit(family, uniform_observations)
    except ValueError as e:
        print(str(e))
        raise

    # Cramer-von Mises statistic
    statistic = np.sum((empirical_cdf - theoretical_cdf) ** 2)

    return float(statistic)


def _prepare_copula_inputs(
    observations: pd.DataFrame,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    """
    Build shared pseudo-observations and empirical copulas for a variable pair.
    """

    cleaned_observations = observations.dropna()
    n_observations = cleaned_observations.shape[0]
    if n_observations == 0:
        raise ValueError('Observations should contain at least one complete row')

    ranks = cleaned_observations.rank(axis=0).to_numpy(dtype=float, copy=False)
    base_uniform = ranks / (n_observations + 1)
    pearson_r = sc.stats.pearsonr(
        cleaned_observations.iloc[:, 0],
        cleaned_observations.iloc[:, 1],
    )[0]

    rotated_uniform = base_uniform.copy()
    rotated_uniform[:, 1] = 1 - rotated_uniform[:, 1]

    empirical_base = emp_copula(base_uniform)
    empirical_rotated = emp_copula(rotated_uniform)

    return empirical_base, empirical_rotated, base_uniform, rotated_uniform, pearson_r


# -------------------------------------------------------------------------
# 2 - Calculating the empirical bi-copula
# -------------------------------------------------------------------------
def emp_copula(data: pd.DataFrame | np.ndarray) -> np.ndarray:
    """
    Calculate the empirical bi-copula.

    Parameters
    ----------
    data : pandas.DataFrame
        Two-column DataFrame of observations.

    Returns
    -------
    np.ndarray
        Empirical copula values.
    """
    data_array = np.asarray(data, dtype=float)
    n_observations = data_array.shape[0]

    comparison_0 = data_array[:, 0][None, :] <= data_array[:, 0][:, None]
    comparison_1 = data_array[:, 1][None, :] <= data_array[:, 1][:, None]
    bivariate_probability = np.count_nonzero(comparison_0 & comparison_1, axis=1)

    empirical_values = bivariate_probability / (n_observations + 1)

    return empirical_values


# --------------------------------------------------------------------------
# 3 - Copula fit function and vectorized copula evaluations
# --------------------------------------------------------------------------
def copulafit(family: str, uniform_observations: pd.DataFrame | np.ndarray) -> np.ndarray:
    """
    Fit a parametric copula and evaluate its CDF on the input data.

    Parameters
    ----------
    family : str
        Copula family name.
    uniform_observations : pandas.DataFrame
        Two-column DataFrame of pseudo-observations on ``[0, 1]``.

    Returns
    -------
    np.ndarray
        Theoretical CDF values evaluated at the input observations.
    """

    observations_array = np.asarray(uniform_observations, dtype=float)
    _, dims = observations_array.shape

    if dims != 2:
        raise ValueError('Input Uobs should be nx2')

    if family == 'Gaussian':
        normal_inverse = sc.stats.norm.ppf(observations_array)
        rho_hat = np.corrcoef(normal_inverse, rowvar=False)
        rho_hat = (rho_hat + rho_hat.transpose()) / 2

    elif family in ['Gumbel', 'Clayton', 'Frank']:
        pass

    else:
        raise ValueError('Copula not included in function copulafit')

    if family == 'Gaussian':
        theoretical_cdf = sc.stats.multivariate_normal(
            mean=np.zeros(dims),
            cov=rho_hat,
            allow_singular=True,
        ).cdf(normal_inverse)
    else:
        parameter = _fit_archimedean_cmle(family, observations_array)
        theoretical_cdf = _archimedean_cdf(family, observations_array, parameter)

    return theoretical_cdf


def _fit_archimedean_cmle(family: str, observations_array: np.ndarray) -> float:
    """
    Fit the Archimedean copula parameter using vectorized CMLE.
    """
    n_observations, dims = observations_array.shape
    pseudo_observations = np.empty_like(observations_array, dtype=float)

    for dimension_index in range(dims):
        order = observations_array[:, dimension_index].argsort()
        ranks = order.argsort()
        pseudo_observations[:, dimension_index] = (ranks + 1) / (n_observations + 1)

    def negative_log_likelihood(parameter):
        parameter_value = float(np.asarray(parameter).reshape(-1)[0])
        log_density = _archimedean_log_pdf(family, pseudo_observations, parameter_value)
        if not np.all(np.isfinite(log_density)):
            return np.finfo(float).max
        return -log_density.sum()

    if family == 'Clayton':
        result = sc.optimize.minimize_scalar(
            negative_log_likelihood,
            bounds=(0, 10),
            method='bounded',
            options={'maxiter': 200},
        )
        return float(result.x)

    if family == 'Gumbel':
        result = sc.optimize.minimize(
            negative_log_likelihood,
            np.array(1.5),
            method='SLSQP',
            bounds=[(1, None)],
            options={'maxiter': 200},
        )
        return float(result.x[0])

    if family == 'Frank':
        result = sc.optimize.minimize_scalar(
            negative_log_likelihood,
            method='Brent',
        )
        return float(result.x)

    raise ValueError('Copula not included in function copulafit')


def _archimedean_pdf(
    family: str,
    observations_array: np.ndarray,
    parameter: float,
) -> np.ndarray:
    """
    Evaluate supported Archimedean copula PDFs for CMLE.
    """
    u_values = observations_array[:, 0]
    v_values = observations_array[:, 1]

    if family == 'Clayton':
        return np.exp(
            np.clip(
                _archimedean_log_pdf(family, observations_array, parameter),
                np.log(np.finfo(float).tiny),
                np.log(np.finfo(float).max),
            )
        )

    if family == 'Gumbel':
        return np.exp(
            np.clip(
                _archimedean_log_pdf(family, observations_array, parameter),
                np.log(np.finfo(float).tiny),
                np.log(np.finfo(float).max),
            )
        )

    if family == 'Frank':
        theta = 1e-8 if np.isclose(parameter, 0.0) else parameter
        exp_theta = np.exp(theta)
        product = (
            theta / (1.0 - exp_theta ** u_values)
            * theta / (1.0 - exp_theta ** v_values)
        )
        generator_sum = (
            -np.log((np.exp(-theta * u_values) - 1.0) / (np.exp(-theta) - 1.0))
            -np.log((np.exp(-theta * v_values) - 1.0) / (np.exp(-theta) - 1.0))
        )
        constant = np.exp(-theta) - 1.0
        inverse_derivative = (
            -constant
            / theta
            * np.exp(generator_sum)
            / (constant + np.exp(generator_sum)) ** 2
        )
        return product * inverse_derivative

    raise ValueError('Copula not included in function copulafit')


def _archimedean_log_pdf(
    family: str,
    observations_array: np.ndarray,
    parameter: float,
) -> np.ndarray:
    """
    Evaluate supported Archimedean copula log-PDFs for stable CMLE.
    """
    u_values = observations_array[:, 0]
    v_values = observations_array[:, 1]

    if family == 'Clayton':
        theta = 1e-8 if np.isclose(parameter, 0.0) else parameter
        log_generator_sum = np.logaddexp(
            -theta * np.log(u_values),
            -theta * np.log(v_values),
        )
        generator_sum = np.exp(log_generator_sum) - 1.0
        return (
            np.log1p(theta)
            + (-theta - 1.0) * (np.log(u_values) + np.log(v_values))
            + (-1.0 / theta - 2.0) * np.log(generator_sum)
        )

    if family == 'Gumbel':
        theta = parameter
        negative_log_u = -np.log(u_values)
        negative_log_v = -np.log(v_values)
        log_negative_log_u = np.log(negative_log_u)
        log_negative_log_v = np.log(negative_log_v)
        log_generator_sum = np.logaddexp(
            theta * log_negative_log_u,
            theta * log_negative_log_v,
        )
        generator_sum_power = np.exp(log_generator_sum / theta)
        return (
            (theta - 1.0) * (log_negative_log_u + log_negative_log_v)
            - np.log(u_values)
            - np.log(v_values)
            + (1.0 / theta - 2.0) * log_generator_sum
            + np.log(theta + generator_sum_power - 1.0)
            - generator_sum_power
        )

    if family == 'Frank':
        density = _archimedean_pdf(family, observations_array, parameter)
        return np.log(np.maximum(density, np.finfo(float).tiny))

    raise ValueError('Copula not included in function copulafit')


def _archimedean_cdf(
    family: str,
    observations_array: np.ndarray,
    parameter: float,
) -> np.ndarray:
    """
    Evaluate supported Archimedean copula CDFs without a Python row loop.
    """
    u_values = observations_array[:, 0]
    v_values = observations_array[:, 1]

    if family == 'Clayton':
        if np.isclose(parameter, 0.0):
            return u_values * v_values
        return np.maximum(
            u_values ** (-parameter) + v_values ** (-parameter) - 1.0,
            0.0,
        ) ** (-1.0 / parameter)

    if family == 'Gumbel':
        return np.exp(
            -(
                (-np.log(u_values)) ** parameter
                + (-np.log(v_values)) ** parameter
            ) ** (1.0 / parameter)
        )

    if family == 'Frank':
        if np.isclose(parameter, 0.0):
            return u_values * v_values
        return -np.log1p(
            np.expm1(-parameter * u_values)
            * np.expm1(-parameter * v_values)
            / np.expm1(-parameter)
        ) / parameter

    raise ValueError('Copula not included in function copulafit')


CVM = cvm
