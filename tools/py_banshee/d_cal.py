# -*- coding: utf-8 -*-
"""
Py_BANSHEE
Authors: Paul Koot, Miguel Angel Mendoza-Lugo, Dominik Paprotny,
         Elisa Ragno, Oswaldo Morales-Nápoles, Daniël Worm

E-mail:  m.a.mendozalugo@tudelft.nl, paulkoot6@gmail.com & O.MoralesNapoles@tudelft.nl

"""
from py_banshee._matplotlib_backend import configure_matplotlib_backend
configure_matplotlib_backend()
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from scipy.linalg import eigh
from typing import Literal
from py_banshee.rankcorr import normal_transform, pearsontorank, ranktopearson
from py_banshee.prediction import ecdf


def gaussian_distance(
    r: np.ndarray,
    data: pd.DataFrame,
    sample_size_1: int = 1000,
    sample_size_2: int = 1000,
    iterations: int = 1000,
    plot: bool = False,
    distance_type: Literal['H', 'KL', 'B', 'G'] = 'H',
    fig_name: str = '',
    save_plot: bool = True,
    **legacy_kwargs: object,
) -> tuple[float, np.ndarray, float, np.ndarray]:
    """
    Measure d-calibration distances between Gaussian-based dependence models.

    Parameters
    ----------
    r : np.ndarray
        Rank-correlation matrix generated using ``bn_rankcorr``.
    data : pandas.DataFrame
        Data used to quantify the NPBN.
    sample_size_1 : int
        Sample size for the ``d-Cal(ERC, NRC)`` resampling test.
    sample_size_2 : int
        Sample size for the ``d-Cal(NRC, BNRC)`` resampling test.
    iterations : int
        Number of resampling iterations used to estimate confidence bands.
    plot : bool
        If ``True``, create the diagnostic plot.
    distance_type : Literal['H', 'KL', 'B', 'G']
        Distance measure used in the d-calibration computation.
    fig_name : str
        Name suffix for the saved figure.
    save_plot : bool
        If ``True``, save the diagnostic plot as a PNG file.

    Returns
    -------
    tuple[float, np.ndarray, float, np.ndarray]
        ``(d_erc, b_erc, d_bnrc, b_bnrc)`` where the arrays are the
        lower and upper quantile bands for the corresponding score.
    """
    if 'R' in legacy_kwargs:
        r = legacy_kwargs.pop('R')
    if 'DATA' in legacy_kwargs:
        data = legacy_kwargs.pop('DATA')
    if 'SampleSize_1' in legacy_kwargs:
        sample_size_1 = legacy_kwargs.pop('SampleSize_1')
    if 'SampleSize_2' in legacy_kwargs:
        sample_size_2 = legacy_kwargs.pop('SampleSize_2')
    if 'M' in legacy_kwargs:
        iterations = legacy_kwargs.pop('M')
    if 'Plot' in legacy_kwargs:
        plot = legacy_kwargs.pop('Plot')
    if 'Type' in legacy_kwargs:
        distance_type = legacy_kwargs.pop('Type')
    if 'SavePlot' in legacy_kwargs:
        save_plot = legacy_kwargs.pop('SavePlot')
    if legacy_kwargs:
        unexpected_args = ', '.join(sorted(legacy_kwargs))
        raise TypeError(f'Unexpected keyword arguments: {unexpected_args}')

    data = data.dropna()

    # Reading the number of variables
    n_variables = data.shape[1]

    # Computing empirical normal rank correlation matrix (NRC)
    normal_data, uniform_data = normal_transform(data)
    rho = np.corrcoef(normal_data, rowvar=False)
    sigma_2 = pearsontorank(rho)

    # Computing the empirical rank correlation matrix (ERC).
    # The empirical distribution based on the rank (U) was obtained already
    # through auxiliary function 1.
    sigma_1 = np.corrcoef(uniform_data, rowvar=False)

    # Bayesian Network's rank correlation matrix (BNRC)
    rank_correlation_bn = r

    # d-calibration scores (auxiliary function 1)
    d_erc = np.squeeze(1 - test_distance(sigma_1, sigma_2, distance_type, n_variables))
    d_bnrc = np.squeeze(1 - test_distance(rank_correlation_bn, sigma_2, distance_type, n_variables))

    # Transforming the Bayesian Network's rank correlation matrix to product
    # moment correlation.
    rho_bn = ranktopearson(rank_correlation_bn)

    # Calculating the range of d-calibration scores for distributions sampled
    # from the empirical normal and Bayesian Network
    d_nr = _sample_d_calibration_scores(
        rho_bn,
        sample_size_1,
        iterations,
        distance_type,
        n_variables,
    )
    d_bn = _sample_d_calibration_scores(
        rho_bn,
        sample_size_2,
        iterations,
        distance_type,
        n_variables,
    )

    # quantile ranges
    q = [.05, .95]  # defining the quantile range
    b_erc = np.quantile(d_nr, q)
    b_bnrc = np.quantile(d_bn, q)

    # Generate plot
    if plot:
        # first subplot with the d-calibration and range for the ERC
        f, x = ecdf(pd.Series(d_nr))

        fig, ax = plt.subplots(figsize=(12, 6), sharex=False, sharey=False, ncols=2, nrows=1)
        ax[0].step(np.array(x), np.array(f), color='k')
        ax[0].plot([d_erc, d_erc], [f[1], 1], 'r', linewidth=2)
        ax[0].set_ylim([f[0], f[-1]])
        ax[0].set_xlabel('d-calibration score',fontsize=15)
        ax[0].set_ylabel('Cumulative density function',fontsize=15)
        ax[0].plot(b_erc, q, 'or', markersize=6)
        ax[0].set_title('d-Cal(ERC,NRC)\n '
                    'in the distribution of\n '
                    'd-Cal(NRC,NRC)\n '+
                    str(sample_size_1) + ' samples in ' + str(iterations) + 'iterations', fontsize=17)
        ax[0].grid(which="both", ls="--", linewidth=.5)
        ax[0].tick_params(axis ='x', labelsize=14, labelrotation=45)
        ax[0].tick_params(axis ='y', labelsize=14)

        
        # second subplot with the d-calibration and range for the BNRC
        f1, x1 = ecdf(pd.Series(d_bn))

        ax[1].step(np.array(x1), np.array(f1), '-k')
        ax[1].plot([d_bnrc, d_bnrc], [f1[1], 1], 'r', linewidth=2)
        ax[1].set_ylim([f1[0], f1[-1]])
        ax[1].set_xlabel('d-calibration score', fontsize=16)
        # ax[0,1].set_ylabel('Cumulative density function')    
        ax[1].plot(b_bnrc, q, 'or', markersize=6)
        ax[1].set_title('d-Cal(NRC,BNRC)\n '
                    'in the distribution of\n '
                    'd-Cal(BNRC,BNRC)\n '+
                    str(sample_size_2) + ' samples in ' + str(iterations) + 'iterations', fontsize=17)
        ax[1].grid(which="both", ls="--", linewidth=.5)
        ax[1].tick_params(axis ='x', labelsize=14, labelrotation=45)
        ax[1].tick_params(axis ='y', labelsize=14)
        plt.tight_layout()
        if save_plot:
            plt.savefig('gaussian_distance_{}.png'.format(fig_name), dpi=220, bbox_inches='tight')
        plt.show()

    if d_erc > b_erc[0] and d_erc < b_erc[1]:
        print(
            'SUCCESS: The d-Cal of the empirical rank correlation matrix (ERC) fall between the confidence intervals of the d-Cal of the normal rank correlation matrix (NRC)\n')
    else:
        print(
            'FAILURE: The d-Cal of the empirical rank correlation matrix (ERC) is out of the confidence intervals of the d-Cal of the normal rank correlation matrix (NRC)\n')

    if d_bnrc > b_bnrc[0] and d_bnrc < b_bnrc[1]:
        print(
            'SUCCESS: The d-Cal of the normal rank correlation matrix (NRC) fall between the confidence intervals of the d-Cal of the BN rank correlation matrix (BNRC)\n')
    else:
        print(
            'FAILURE: The d-Cal of the normal rank correlation matrix (NRC) is out of the confidence intervals of the d-Cal of the BN rank correlation matrix (BNRC)\n')

    return float(d_erc), b_erc, float(d_bnrc), b_bnrc


def _sample_d_calibration_scores(
    rho_bn: np.ndarray,
    sample_size: int,
    iterations: int,
    distance_type: Literal['H', 'KL', 'B', 'G'],
    n_variables: int,
) -> np.ndarray:
    """
    Sample d-calibration scores in chunks to avoid excessive memory use.
    """
    scores = np.empty(iterations)
    mean = np.zeros(n_variables)
    start = 0
    chunk_size = _calibration_chunk_size(sample_size, n_variables)

    while start < iterations:
        stop = min(start + chunk_size, iterations)
        current_iterations = stop - start

        # drawing random normal samples from the BN's correlation matrix
        z_1 = np.random.multivariate_normal(mean, rho_bn, (current_iterations, sample_size))
        z_2 = np.random.multivariate_normal(mean, rho_bn, (current_iterations, sample_size))

        # computing correlation matrix for the sampled normal distribution
        rho_1 = _batched_corrcoef(z_1)
        rho_2 = _batched_corrcoef(z_2)

        # transforming product moment correlation to rank correlation
        s_1 = pearsontorank(rho_1)
        s_2 = pearsontorank(rho_2)

        # d-calibration score computed with auxiliary function 2
        scores[start:stop] = 1 - _test_distance_batch(s_1, s_2, distance_type, n_variables)
        start = stop

    return scores


def _calibration_chunk_size(sample_size: int, n_variables: int) -> int:
    """
    Choose a chunk size that keeps vectorized sampling memory bounded.
    """
    max_elements = 4_000_000
    elements_per_iteration = max(sample_size * n_variables * 2, 1)
    return max(1, min(256, max_elements // elements_per_iteration))


def _batched_corrcoef(samples: np.ndarray) -> np.ndarray:
    """
    Compute row-variable correlation matrices for batched samples.
    """
    centered = samples - np.mean(samples, axis=1, keepdims=True)
    covariance = centered.transpose(0, 2, 1) @ centered
    scale = np.sqrt(np.diagonal(covariance, axis1=1, axis2=2))
    correlation = covariance / scale[:, :, None] / scale[:, None, :]
    return np.clip(correlation, -1.0, 1.0)


def _test_distance_batch(
    sigma_1: np.ndarray,
    sigma_2: np.ndarray,
    distance_type: Literal['H', 'KL', 'B', 'G'],
    n_variables: int,
) -> np.ndarray:
    """
    Compute distances between batches of correlation matrices.
    """
    if sigma_1.ndim == 2:
        return np.asarray([test_distance(sigma_1, sigma_2, distance_type, n_variables)])

    if np.any(np.isnan(sigma_1)) or np.any(np.isinf(sigma_1)):
        raise ValueError("Sigma1 contains NaN or Inf values.")
    if np.any(np.isnan(sigma_2)) or np.any(np.isinf(sigma_2)):
        raise ValueError("Sigma2 contains NaN or Inf values.")

    epsilon = 1e-10  # A small value
    identity = np.eye(n_variables)
    sigma_1 = sigma_1 + epsilon * identity
    sigma_2 = sigma_2 + epsilon * identity

    # Distance calculation
    if distance_type == 'H':
        # Hellinger distance
        # elements of the distance equation
        _, logdet_1 = np.linalg.slogdet(sigma_1)
        _, logdet_2 = np.linalg.slogdet(sigma_2)
        _, logdet_average = np.linalg.slogdet((1 / 2) * sigma_1 + (1 / 2) * sigma_2)
        a = np.exp(0.25 * logdet_1 + 0.25 * logdet_2 - 0.5 * logdet_average)
        # equation proper
        return np.sqrt(np.maximum(1 - a, 0.0))
    elif distance_type == 'KL':
        # Symmetric Kullback-Leibler divergence
        inv_1 = np.linalg.inv(sigma_1)
        inv_2 = np.linalg.inv(sigma_2)
        trace_terms = np.einsum('...ij,...ji->...', inv_1, sigma_2) + \
            np.einsum('...ij,...ji->...', sigma_1, inv_2) - 2 * n_variables
        return 0.5 * trace_terms
    elif distance_type == 'B':
        # Bhattacharyya distance
        _, logdet_1 = np.linalg.slogdet(sigma_1)
        _, logdet_2 = np.linalg.slogdet(sigma_2)
        _, logdet_average = np.linalg.slogdet((1 / 2) * sigma_1 + (1 / 2) * sigma_2)
        return 0.5 * (logdet_average - 0.5 * logdet_1 - 0.5 * logdet_2)
    elif distance_type == 'G':
        # G distance (Abou Moustafa et al. 2010)
        return np.asarray([
            test_distance(sigma_1[index], sigma_2[index], distance_type, n_variables)
            for index in range(sigma_1.shape[0])
        ])
    else:
        raise ValueError('Error: Type not recognized')


# -------------------------------------------------------------------------
# 2 - Compute distance between matrices
# -------------------------------------------------------------------------
def test_distance(
    sigma_1: np.ndarray,
    sigma_2: np.ndarray,
    distance_type: Literal['H', 'KL', 'B', 'G'],
    n_variables: int,
) -> float:
    """
    Compute a distance between two correlation matrices.

    Parameters
    ----------
    sigma_1 : numpy.ndarray
        Correlation matrix of the first distribution.
    sigma_2 : numpy.ndarray
        Correlation matrix of the second distribution.
    distance_type : Literal['H', 'KL', 'B', 'G']
        Distance measure to compute.
    n_variables : int
        Number of variables represented by the matrices.

    Returns
    -------
    float
        Distance value between the matrices.
    """

    if np.any(np.isnan(sigma_1)) or np.any(np.isinf(sigma_1)):
        raise ValueError("Sigma1 contains NaN or Inf values.")
    if np.any(np.isnan(sigma_2)) or np.any(np.isinf(sigma_2)):
        raise ValueError("Sigma2 contains NaN or Inf values.")
        
    epsilon = 1e-10  # A small value
    sigma_1 = sigma_1 + epsilon * np.eye(sigma_1.shape[0])
    sigma_2 = sigma_2 + epsilon * np.eye(sigma_2.shape[0])
         
    # Distance calculation
    if distance_type == 'H':
        # Hellinger distance
        # elements of the distance equation
        _, logdet_1 = np.linalg.slogdet(sigma_1)
        _, logdet_2 = np.linalg.slogdet(sigma_2)
        _, logdet_average = np.linalg.slogdet((1 / 2) * sigma_1 + (1 / 2) * sigma_2)
        a = np.exp(0.25 * logdet_1 + 0.25 * logdet_2 - 0.5 * logdet_average)
        # equation proper
        d_value = np.sqrt(max(1 - a, 0.0))
    elif distance_type == 'KL':
        # Symmetric Kullback-Leibler divergence
        inv_1 = np.linalg.inv(sigma_1)
        inv_2 = np.linalg.inv(sigma_2)
        d_value = (1 / 2) * np.trace(inv_1 @ sigma_2 + sigma_1 @ inv_2 - 2 * np.identity(sigma_1.shape[0]))

    elif distance_type == 'B':
        # Bhattacharyya distance
        _, logdet_1 = np.linalg.slogdet(sigma_1)
        _, logdet_2 = np.linalg.slogdet(sigma_2)
        _, logdet_average = np.linalg.slogdet((1 / 2) * sigma_1 + (1 / 2) * sigma_2)
        d_value = (1 / 2) * (logdet_average - 0.5 * logdet_1 - 0.5 * logdet_2)
    elif distance_type == 'G':
        # G distance (Abou Moustafa et al. 2010)
        eigenvalues = eigh(sigma_1, sigma_2, eigvals_only=True)
        d_value = (sum((np.square(np.log(eigenvalues))))) ** (1 / 2)
    else:
        raise ValueError('Error: Type not recognized')

    return np.asarray(d_value).item()
