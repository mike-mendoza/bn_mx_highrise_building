# -*- coding: utf-8 -*-
"""
Py_BANSHEE
Authors: Paul Koot, Miguel Angel Mendoza-Lugo, Dominik Paprotny,
         Elisa Ragno, Oswaldo Morales-Nápoles, Daniël Worm
"""
import sys
import os
import math
import networkx as nx
import pandas as pd
from typing import Any
from py_banshee._matplotlib_backend import configure_matplotlib_backend
configure_matplotlib_backend()
from matplotlib import pyplot as plt


def _dag_layers(graph: nx.DiGraph) -> dict[Any, int]:
    """Assign DAG levels for a cleaner left-to-right layout."""
    levels = {}
    for node in nx.topological_sort(graph):
        predecessors = list(graph.predecessors(node))
        levels[node] = 0 if not predecessors else max(levels[parent] + 1 for parent in predecessors)
    return levels


def bn_visualize(
    parent_cell: list[list[int]],
    r: Any,
    names: list[str],
    data: pd.DataFrame | None = None,
    fig_name: str = "",
    node_positions: dict[str, tuple[float, float]] | None = None,
    save_plot: bool = True,
) -> str:
    """Visualize a Bayesian Network using only NetworkX + Matplotlib.

    Creates a PNG image in the current working directory:
    BN_visualize_<fig_name>.png

    If `data` is provided as a DataFrame, node labels include mean/std and
    an extra PNG with marginal histograms is also saved.

    Parameters
    ----------
    node_positions : dict, optional
        Mapping of node name to a 2D coordinate pair, e.g.
        ``{"A": (0.0, 1.0), "B": (1.5, 0.5)}``. When provided, these
        coordinates are used instead of the automatic layout.
    """
    graph = nx.DiGraph()
    graph.add_nodes_from(names)

    edge_labels = {}
    for i in range(len(names)):
        for j in parent_cell[i]:
            parent = names[j]
            child = names[i]
            graph.add_edge(parent, child)
            edge_labels[(parent, child)] = f"{r[j, i]:.2f}"

    if node_positions is not None:
        unknown_nodes = set(node_positions) - set(names)
        if unknown_nodes:
            raise ValueError(
                "node_positions contains nodes not present in names: "
                + ", ".join(sorted(unknown_nodes))
            )

        missing_nodes = [node for node in names if node not in node_positions]
        if missing_nodes:
            raise ValueError(
                "node_positions is missing coordinates for nodes: "
                + ", ".join(missing_nodes)
            )

        pos = {}
        for node in names:
            coords = node_positions[node]
            if not hasattr(coords, "__iter__") or len(coords) != 2:
                raise ValueError(
                    f"Coordinates for node '{node}' must be a 2D pair like (x, y)."
                )
            pos[node] = (float(coords[0]), float(coords[1]))
    else:
        # Prefer layered layout for DAG; fallback to spring if needed
        try:
            if nx.is_directed_acyclic_graph(graph):
                layers = _dag_layers(graph)
                for node in graph.nodes:
                    graph.nodes[node]["layer"] = layers[node]
                pos = nx.multipartite_layout(graph, subset_key="layer", align="horizontal")
                # Invert vertical orientation while preserving horizontal coordinates.
                pos = {node: (coords[0], -coords[1]) for node, coords in pos.items()}
            else:
                pos = nx.spring_layout(graph, seed=42, k=1.0)
        except Exception:
            pos = nx.spring_layout(graph, seed=42, k=1.0)


    # Labels
    if save_plot and isinstance(data, pd.DataFrame):
        labels = {}
        for n in names:
            if n in data.columns:
                s = data[n].dropna()
                if len(s) > 0:
                    #labels[n] = f"{n}\n$\\mu$={s.mean():.2g}"
                    labels[n] = f"{n}"
                else:
                    labels[n] = f"{n}\n(no data)"
            else:
                labels[n] = n
    else:
        labels = {n: n for n in names}

    # Draw BN
    node_count = len(names)
    if node_count > 20:
        shrink_factor = min(20 / node_count, 1.0)
        node_size = max(900, int(3400 * shrink_factor))
        label_font_size = max(6, int(9 * math.sqrt(shrink_factor)))
    else:
        node_size = 3400
        label_font_size = 9
    fig, ax = plt.subplots(figsize=(max(8, 1.6 * len(names)), max(6, 1.1 * len(names))))

    nx.draw_networkx_nodes(
        graph,
        pos,
        ax=ax,
        node_size=node_size,
        node_color="#DCEBFF",
        edgecolors="#2F5D8A",
        linewidths=1.5,
    )

    edge_artists = nx.draw_networkx_edges(
        graph,
        pos,
        ax=ax,
        edgelist=list(graph.edges()),
        arrows=True,
        arrowstyle="-|>",
        arrowsize=25,              # larger arrowheads for visibility
        width=1.8,
        edge_color="#222222",
        node_size=node_size,       # ensures proper clipping near nodes
        min_source_margin=10,
        min_target_margin=22,      # keep arrowheads visible before target node
        connectionstyle="arc3,rad=0.04",
    )

    # Slightly stronger visibility
    for artist in edge_artists:
        artist.set_alpha(0.95)

    nx.draw_networkx_labels(graph, pos, labels=labels, ax=ax, font_size=label_font_size)
    nx.draw_networkx_edge_labels(
        graph,
        pos,
        edge_labels=edge_labels,
        ax=ax,
        font_size=8,
        font_color="#8B0000",
        label_pos=0.5,
        bbox=dict(facecolor="white",
                  edgecolor="none",
                  alpha=0.2, pad=0.2)
    )

    ax.set_title("Bayesian Network")
    ax.set_axis_off()
    ax.margins(0.1)  # avoid clipping arrows near borders
    ax.set_aspect("equal", adjustable="datalim")
    plt.tight_layout()

    suffix = fig_name if fig_name else "network"
    bn_png = os.path.join(os.getcwd(), f"BN_visualize_{suffix}.png")
    if save_plot:
        fig.savefig(bn_png, dpi=220, bbox_inches="tight")
    plt.show()
    #plt.close(fig)

    # Optional: save marginal histograms (matplotlib only)
    hist_png = None
    if isinstance(data, pd.DataFrame):
        cols = [c for c in names if c in data.columns]
        if cols:
            ncols = min(3, len(cols))
            nrows = math.ceil(len(cols) / ncols)
            fig_h, axes = plt.subplots(nrows, ncols, figsize=(2.2 * ncols, 1.5 * nrows))
            axes = axes if isinstance(axes, (list, tuple)) else (
                axes.flatten() if hasattr(axes, "flatten") else [axes]
            )
            axes = list(axes)

            for idx, col in enumerate(cols):
                axh = axes[idx]
                axh.hist(data[col].dropna(), bins=30, edgecolor="black", alpha=0.75)
                axh.set_title(col)
                axh.set_xlabel("Value")
                axh.set_ylabel("Count")

            for k in range(len(cols), len(axes)):
                axes[k].axis("off")

            plt.tight_layout()
            hist_png = os.path.join(os.getcwd(), f"BN_visualize_{suffix}_marginals.png")
            fig_h.savefig(hist_png, dpi=200, bbox_inches="tight")
            plt.close(fig_h)

    if hist_png:
        return f"BN plot saved in: {bn_png}\nMarginal histograms saved in: {hist_png}"
    return f"BN plot saved in: {bn_png}"
