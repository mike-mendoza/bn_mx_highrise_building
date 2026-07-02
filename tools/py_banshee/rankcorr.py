# -*- coding: utf-8 -*-
"""
Py_BANSHEE
Authors: Paul Koot, Miguel Angel Mendoza-Lugo, Dominik Paprotny,
         Elisa Ragno, Oswaldo Morales-Nápoles, Daniël Worm

E-mail:  m.a.mendozalugo@tudelft.nl, paulkoot6@gmail.com & O.MoralesNapoles@tudelft.nl
"""
import argparse
import scipy.stats as st
import numpy as np
import pingouin as pg
from py_banshee._matplotlib_backend import configure_matplotlib_backend
configure_matplotlib_backend()
import matplotlib.pyplot as plt
import pandas as pd
from typing import Any


def bn_rankcorr(
    parent_structure: list[list[int]],
    data: pd.DataFrame | list[list[float]],
    var_names: list[str],
    is_data: bool = True,
    plot: bool = False,
    fig_name: str = '',
    save_plot: bool = False,
) -> np.ndarray:
    """
    Build a rank-correlation matrix from a Bayesian Network structure.

    Parameters
    ----------
    parent_structure : list[list[int]]
        Network structure. Each entry contains the parent indices for one node.
    data : pandas.DataFrame | list[list[float]]
        Either empirical data aligned with ``parent_cell`` or conditional
        correlations per arc, depending on ``is_data``.
    var_names : list[str]
        Node names used in the optional plot.
    is_data : bool
        If ``True``, ``data`` contains empirical observations. If ``False``,
        ``data`` contains conditional rank correlations.
    plot : bool
        If ``True``, plot the resulting rank-correlation matrix.
    fig_name : str
        Reserved figure name suffix for compatibility.

    Returns
    -------
    numpy.ndarray
        Rank-correlation matrix for the network.
    """
    #check if is DAG
    if not is_parent_structure_dag(parent_structure, len(var_names)):
        raise ValueError("The provided parent structure does not define a valid DAG.")

    # Checking validity of the input dimensions
    if is_data:
        if data.shape[1] != len(parent_structure):
            raise argparse.ArgumentTypeError('Number of data columns does not match the number of parent cells')
            # Reading the number of variables
        n_variables = data.shape[1]

    if not is_data:
        if len(data) != len(parent_structure):
            raise argparse.ArgumentTypeError('Number of data columns does not match the number of parent cells')
            # Reading the number of variables
        n_variables = len(data)

    # Constructing a valid 'sampling order', which means that the node with no 
    # parents will be the first in the sampling order (SO) and so forth.
    sampling_order = []
    while len(sampling_order) < n_variables:
        # Storing the elements in [0:N] not contained in [sampling_order]
        # (using auxiliary function 9)
        indices = list_dif(range(n_variables), sampling_order)
        for i in indices:
            # qq is empty if the parents of i are already contained in SO
            qq = list_dif(parent_structure[i], sampling_order)
            if not qq:
                # in case qq is empty, adding i to the sampling order
                sampling_order.append(i)

    # Creating a data matrix out of specified rank correlation matrix, if such
    # input was chosen. 
    if not is_data:
        import copy
        data_r_to_p = copy.deepcopy(data)
        for i in range(len(data)):
            for j in range(len(data[i])):
                # Transforming Spearman's into Pearson's correlation 
                # (auxiliary function 1)
                data_r_to_p[i][j] = ranktopearson(data_r_to_p[i][j])

    # Transforming the data to standard normal (auxiliary function 7)
    if is_data:
        norm_data, _ = normal_transform(data)

    # Initializing the correlation matrix R
    rank_correlation = np.zeros((n_variables, n_variables))
    np.fill_diagonal(rank_correlation, 1)

    # Initializing a cell containing information during the recursive
    # calculation of the correlation matrix given the network 
    # (see PartCorr function (3))
    cache = [[None] * n_variables for _ in range(n_variables)]

    # Starting the loop for recursively calculating the correlation matrix by
    # the second node
    for i in range(1, n_variables):
        # Variables for the looping
        cond = []  # Vector storing the conditionalized variables
        partial_correlations = np.zeros(i)
        counter = 0  # Counter for recursive estimation

        seq = parent_structure[sampling_order[i]]
        seq2 = list_dif(sampling_order[0:i], seq)
        # SO!) nodes that are not parents

        # Looping over the parents of the i-th node
        for j in seq:
            if not is_data:
                partial_correlations[counter] = data_r_to_p[sampling_order[i]][len(cond)]
            else:
                # Calculating the partial correlation between the node 
                # (normdata(:,SO(i))) at its parent (normdata(:,j)) given the
                # conditioning variable(s) (normdata(:,cond))
                partial_correlations[counter] = pg.partial_corr(data=norm_data,
                                             x=norm_data.columns[sampling_order[i]],
                                             y=norm_data.columns[j],
                                             covar=list(norm_data.columns[idx]
                                                        for idx in cond),
                                             method='pearson').r.values[0]
            s = partial_correlations[counter]

            # Looping over all the remaining parents
            for k in range(len(cond) - 1, -1, -1):
                # Recursivelly calculating the correlation between nodes 
                # accounting for the conditional/partial correlation 
                # established by the BN (auxiliary function 3)
                [cache, r1] = part_corr(j, cond[k], cond[0:k], rank_correlation, cache, n_variables + 1)
                # Based on the conditional/partial correlation, calculating the
                # resulting correlation coefficient (all the properties of the 
                # correlation matrix are guaranteed)
                shat = s * np.sqrt((1 - partial_correlations[k] ** 2) * (1 - (r1) ** 2)) + partial_correlations[k] * r1
                s = shat
            if np.isnan(s):
                rank_correlation[sampling_order[i], j] = s
                rank_correlation[j, sampling_order[i]] = s
                print('Error, s = nan')
                print('j= ' + str(j) + ', k= ' + str(k))
            else:
                # Saving the correlation coefficients calculated in the upper 
                # and lower triangle of the matrix R.
                rank_correlation[sampling_order[i], j] = s
                rank_correlation[j, sampling_order[i]] = s
            counter += 1
            if not cond:
                cond = [j]
            else:
                cond.append(j)

        # Looping over the previous nodes (based on the ordering in SO) which 
        # are not parents, stored in seq2.
        for j in seq2:
            partial_correlations[counter] = 0
            s = partial_correlations[counter]
            for k in range(len(cond) - 1, -1, -1):
                if partial_correlations[k] != 0 or s != 0:
                    # Recursively calculating the correlation between nodes 
                    # accounting for the conditional/partial correlation 
                    # established by the BN (auxiliary function 3)
                    cache, r1 = part_corr(j, cond[k], cond[0:k], rank_correlation, cache, n_variables + 1)
                    # Based on the conditional/partial correlation, calculating 
                    # the resulting correlation coefficient (all the properties 
                    # of the correlation matrix are guaranteed)
                    shat = s * np.sqrt((1 - partial_correlations[k] ** 2) * (1 - (r1) ** 2)) + partial_correlations[k] * r1
                    s = shat

            # Storing the results
            rank_correlation[sampling_order[i], j] = s
            rank_correlation[j, sampling_order[i]] = s
            counter += 1
            if not cond:
                cond = [j]
            else:
                cond.append(j)
    # Transforming Pearson's correlation into Spearman's rank correlation 
    # (auxiliary function 2)
    rank_correlation = pearsontorank(rank_correlation)
    if plot:
        rank_corr_mat_fig(var_names, rank_correlation, fig_name, save_plot=save_plot)

    return rank_correlation


# ----------------------------------------------------------------------------
# AUXILIARY FUNCTIONS
# ----------------------------------------------------------------------------
#
# ----------------------------------------------------------------------------
# 1 - Transforming Spearman's rank correlation into Pearson's correlation
# ----------------------------------------------------------------------------
def ranktopearson(r_rank: float | np.ndarray) -> float | np.ndarray:
    """
    Transform Spearman rank correlation to Pearson correlation.

    Parameters
    ----------
    r_rank : float | np.ndarray
        Spearman rank correlation.

    Returns
    -------
    float | np.ndarray
        Pearson correlation.
    """

    # Transforming rank correlation (R) into Pearson's correlation (r)
    r = 2 * np.sin((np.pi / 6) * r_rank)
    return r


# ----------------------------------------------------------------------------
# 2 - Transforming Pearson's correlation into Spearman's rank correlation
# ----------------------------------------------------------------------------
def pearsontorank(r_pearson: float | np.ndarray) -> float | np.ndarray:
    """
    Transform Pearson correlation to Spearman rank correlation.

    Parameters
    ----------
    r_pearson : float | np.ndarray
        Pearson correlation.

    Returns
    -------
    float | np.ndarray
        Spearman rank correlation.
    """

    # Transforming Pearson's correlation (r) into rank correlation (R)
    rank_correlation = (6 / np.pi) * np.arcsin(r_pearson / 2)
    return rank_correlation


# ----------------------------------------------------------------------------
# 3 - Calculating the partial correlation with a recursive approach 
# (different from the standard Matlab function partialcorr).
# ----------------------------------------------------------------------------
def part_corr(
    i: int,
    j: int,
    cond: list[int],
    r: np.ndarray,
    cache: list[list[Any]],
    m: int,
) -> tuple[list[list[Any]], float]:
    """
    Calculate partial correlation recursively and cache intermediate results.

    Parameters
    ----------
    i : int
        First variable index.
    j : int
        Second variable index.
    cond : list[int]
        Conditioning variable indices.
    r : numpy.ndarray
        Partially filled correlation matrix.
    cache : list[list[Any]]
        Cached intermediate partial-correlation results.
    m : int
        Number of nodes plus one.

    Returns
    -------
    tuple[list[list[Any]], float]
        Updated cache and the computed partial correlation.
    """

    # Ordering of the indices
    s = np.sort([i, j])
    isort = s[0]
    jsort = s[1]

    # Defining the number of conditioning variables
    n = len(cond)

    # If the conditioning variable vector is empty, then the value is
    # obtained from the correlation matrix    
    if n == 0:
        partial_r = r[i, j]
        return cache, partial_r

    # Extracting information on the cell L (from previous calculations)
    cache_entry = cache[isort][jsort]

    # Calculating the index with auxiliary functions (4) and (6)
    if cache_entry:
        # If Lc has only one record, list has only one dimension, see except
        try:
            index = search_([item[0] for item in cache_entry], calc_val(cond, m))
        except IndexError as e:
            # Deal with exception
            index = search_([cache_entry[0]], calc_val(cond, m))
        if index:
            partial_r = cache_entry[index][1]
            return cache, partial_r

    [cache, r1] = part_corr(i, j, cond[1:n], r, cache, m)
    [cache, r2] = part_corr(i, cond[0], cond[1:n], r, cache, m)
    [cache, r3] = part_corr(j, cond[0], cond[1:n], r, cache, m)

    # Calculating partial correlation of [(i,j) | (cond(1),cond(2:n))]
    partial_r = (r1 - r2 * r3) / ((1 - (r2) ** 2) * (1 - (r3) ** 2)) ** (0.5)

    # Saving the results (auxiliary functions 4 and 5)
    cache[isort][jsort] = add_corr(cache[isort][jsort], calc_val(cond, m), partial_r)

    return cache, partial_r


# ----------------------------------------------------------------------------
# 4 - Calculating an index for the recursive procedure in PartCorr
# ----------------------------------------------------------------------------
def calc_val(cond: list[int], m: int) -> int:
    """
    Calculate a cache key for the recursive partial-correlation procedure.

    Parameters
    ----------
    cond : list[int]
        Conditioning variable indices.
    m : int 
        Number of nodes plus one.

    Returns
    -------
    int
        Cache key value.
    """
    n = len(cond)
    sc = sorted(cond)
    if (n == 0):
        v = 0
        return v

    v = 0
    for i in range(0, n):
        v = (v + (sc[i] + 1) * m ** i)
        v = np.array([v])[0]

    return v


# ----------------------------------------------------------------------------
# 5 - Adding correlation to cell L
# ----------------------------------------------------------------------------
def add_corr(cache_entry: list[Any] | None, val: int, r: float) -> list[Any]:
    """
    Insert a cached partial correlation into a sorted cache entry.

    Parameters
    ----------
    cache_entry : list[Any] | None
        Cache entry to update.
    val : int
        Cache key.
    r : float
        Partial correlation value.

    Returns
    -------
    list[Any]
        Updated cache entry.
    """

    if not cache_entry:
        cache_entry = [val, r]
        return cache_entry
    # If Lc has only one record, list has only one dimension, e.g. [2,0.378]
    try:
        if np.issubdtype(cache_entry[0], np.integer):
            entry_indices = [cache_entry[0]]
        # Else: get all first elements from a list like [[0,0,257],[2,0.378]]
        else:
            entry_indices = [item[0] for item in cache_entry]
    except TypeError as e:
        entry_indices = [item[0] for item in cache_entry]

    n1 = 0
    n2 = len(entry_indices) + 1

    while ((n2 - n1) >= 2):
        n = int(np.ceil((n1 + n2) / 2))
        if (entry_indices[n - 1] == val):
            index = n - 1
            return cache_entry
        else:
            if (entry_indices[n - 1] < val):
                n1 = n
            else:
                n2 = n

    # If Lc has only one record, list has only one dimension, e.g. [2,0.378]
    try:
        if np.issubdtype(cache_entry[0], np.integer):
            cache_entry = [cache_entry]
    except TypeError as e:
        # Catch if Lc has more than one dimension (i.e. more than one elements)
        pass

    cache_entry.insert(n1, [val, r])
    return cache_entry


# ----------------------------------------------------------------------------
# 6 - A search function for the recursive procedure in PartCorr
# ----------------------------------------------------------------------------
def search_(cache_entry: list[int], val: int) -> int:
    """
    Search a cache entry for a previously computed key.

    Parameters
    ----------
    cache_entry : list[int]
        Existing cache keys.
    val : int
        Key to search for.

    Returns
    -------
    int
        Matching index, or ``0`` if not found.
    """

    n1 = 0
    n2 = len(cache_entry) - 1
    while n1 <= n2:
        n = np.floor((n1 + n2) / 2).astype('int')
        if cache_entry[n] == val:
            index = n
            return index
        else:
            if cache_entry[n] < val:
                n1 = n + 1
            else:
                n2 = n - 1
    index = 0
    return index


# ----------------------------------------------------------------------------
# 7 - Transforming data into ranked (uniform) and standard normal distribution
# ----------------------------------------------------------------------------
def normal_transform(data: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Transform data to uniform ranks and standard-normal scores.

    Parameters
    ----------
    data : pandas.DataFrame
        Input data.

    Returns
    -------
    tuple[pandas.DataFrame, pandas.DataFrame]
        Ranked standard-normal data and ranked uniform data.
    """

    M = data.shape[0]  # Reading number of observations per node
    ranks = data.rank(axis=0)
    u_hat = ranks / (M + 1)
    norm_data = pd.DataFrame(data=st.norm.ppf(u_hat), columns=u_hat.columns)
    norm_data.replace([np.inf, -np.inf], 0, inplace=True)  # Adjusting abnormal values
    return norm_data, u_hat


# ----------------------------------------------------------------------------
# 8 - Plot Rank Correlation matrix
# ----------------------------------------------------------------------------

def rank_corr_mat_fig(names_bn: list[str],
                      r_bn: np.ndarray,
                      figname: str = '',
                      save_plot: bool = False) -> None:
    """
    Plot a cleaner rank correlation heatmap and save to rank_corr_matrix.png.

    Parameters
    ----------
    names_bn : list[str]
        BN node names.
    r_bn : numpy.ndarray
        Correlation matrix.

    Returns
    -------
    None.
    """
    nam = list(names_bn)
    r = np.asarray(r_bn, dtype=float)

    # Safety check
    if r.ndim != 2 or r.shape[0] != r.shape[1]:
        raise ValueError("RBN must be a square 2D matrix.")
    if len(nam) != r.shape[0]:
        raise ValueError("Length of NamesBN must match RBN dimensions.")

    n = len(nam)

    # Dynamic figure size by matrix size
    fig_w = min(max(8.0, 0.55 * n), 8.0)
    fig_h = min(max(6.0, 0.50 * n), 6.0)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=150)

    # Symmetric color limits for balanced positive/negative visualization
    vmax = np.nanmax(np.abs(r))
    vmax = 1.0 if vmax == 0 or np.isnan(vmax) else min(1.0, vmax)

    im = ax.imshow(
        r,
        cmap="RdBu_r",   # blue-white-red style
        vmin=-vmax,
        vmax=vmax,
        interpolation="nearest",
        aspect="equal"
    )

    # Colorbar
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    #cbar.set_label("Spearman rank correlation", fontsize=11, fontweight="semibold")
    cbar.ax.tick_params(labelsize=9)

    # Tick density control for large matrices
    if n <= 25:
        xticks = np.arange(n)
        yticks = np.arange(n)
        xlabels = nam
        ylabels = nam
    elif n <= 80:
        step = max(1, int(round(n / 20)))
        xticks = np.arange(0, n, step)
        yticks = np.arange(0, n, step)
        xlabels = [nam[i] for i in xticks]
        ylabels = [nam[i] for i in yticks]
    else:
        step = max(1, int(round(n / 30)))
        xticks = np.arange(0, n, step)
        yticks = np.arange(0, n, step)
        xlabels = [nam[i] for i in xticks]
        ylabels = [nam[i] for i in yticks]

    ax.set_xticks(xticks)
    ax.set_yticks(yticks)
    ax.set_xticklabels(xlabels, rotation=45, ha="right", fontsize=9)
    ax.set_yticklabels(ylabels, fontsize=9)

    # Subtle cell grid for readability
    ax.set_xticks(np.arange(-0.5, n, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n, 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=0.35, alpha=0.6)
    ax.tick_params(which="minor", bottom=False, left=False)

    # Annotate values for small/medium matrices only
    if n <= 14:
        for i in range(n):
            for j in range(n):
                val = r[i, j]
                if np.isnan(val):
                    txt = ""
                else:
                    txt = f"{val:.2f}"
                # White text on stronger colors, dark text near zero
                text_color = "white" if abs(val) > 0.55 * vmax else "#1E1E1E"
                ax.text(j, i, txt, ha="center", va="center",
                        fontsize=8, color=text_color)
    elif n <= 25:
        for i in range(n):
            for j in range(n):
                if i == j:
                    ax.text(j, i, "1.00", ha="center", va="center",
                            fontsize=7, color="white")

    ax.set_title("Rank Correlation Matrix", fontsize=13,  pad=10)
    plt.tight_layout()
    if save_plot:
        output_file = "rank_corr_matrix.png" if figname == '' else figname
        if not output_file.lower().endswith(".png"):
            output_file = f"{output_file}.png"
        plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.show()

    return None
# ----------------------------------------------------------------------------
# 9 - Subtract two lists
# ----------------------------------------------------------------------------

def list_dif(li1: range | list[int], li2: list[int]) -> list[int]:
    """
    Subtract two lists.

    Parameters
    ----------
    li1 : range | list[int]
        Base values.
    li2 : list[int]
        Values to remove from ``li1``.

    Returns
    -------
    list[int]
        Elements in ``li1`` that are not present in ``li2``.
    """
    return list(list(set(li1) - set(li2)))



def is_parent_structure_dag(parents, n_nodes):
    """Return True if the parent-list structure defines a valid DAG."""
    if len(parents) != n_nodes:
        return False

    adjacency = [[] for _ in range(n_nodes)]
    for child, parent_list in enumerate(parents):
        for parent in parent_list:
            if not isinstance(parent, (int, np.integer)):
                return False
            if parent < 0 or parent >= n_nodes or parent == child:
                return False
            adjacency[parent].append(child)

    state = [0] * n_nodes  # 0=unvisited, 1=visiting, 2=visited

    def dfs(node):
        state[node] = 1
        for neighbor in adjacency[node]:
            if state[neighbor] == 1:
                return True
            if state[neighbor] == 0 and dfs(neighbor):
                return True
        state[node] = 2
        return False

    for node in range(n_nodes):
        if state[node] == 0 and dfs(node):
            return False
    return True


PartCorr = part_corr
NormalTransform = normal_transform
