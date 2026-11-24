"""Matplotlib figures for the Team 3 experiment.

Every figure is drawn with the ``Agg`` backend so notebook and CLI generation
stay headless.  Figures render only precomputed fold-keyed artifacts produced by
:func:`src.pipeline.run_experiment`; no fitting happens here.
"""

from __future__ import annotations

import math
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")

import matplotlib.patches as mpatches  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.path import Path  # noqa: E402

from .pipeline import ALPHABET  # noqa: E402

NODE_SIZE = 1400
PRIMARY_K = 2
PRIMARY_H = 1
PRIMARY_THRESHOLD = 0.1
PRIMARY_MIN_COUNT = 5


def automaton_graph(transitions: pd.DataFrame, min_prob: float = 0.0):
    """Build a symbol-labelled ``MultiDiGraph`` from precomputed transitions.

    ``transitions`` has columns ``source, symbol, target, count, probability``.
    Edges with ``probability < min_prob`` are omitted.  A ``MultiDiGraph`` keeps
    distinct emitted symbols on the same source/target pair as separate edges
    instead of overwriting earlier ones.
    """
    import networkx as nx

    graph = nx.MultiDiGraph()
    for row in transitions.itertuples(index=False, name=None):
        source, symbol, target, count, probability = row
        if probability < min_prob:
            continue
        graph.add_node(source)
        graph.add_node(target)
        graph.add_edge(
            source,
            target,
            symbol=symbol,
            count=int(count),
            probability=float(probability),
        )
    return graph


def _node_radius_data(ax, node_size: float = NODE_SIZE) -> float:
    """Return the drawn node marker radius in data coordinates."""
    fig = ax.figure
    fig.canvas.draw()
    radius_px = math.sqrt(node_size / math.pi) * fig.dpi / 72.0
    (x0, y0), (x1, y1) = ax.transData.transform([(0.0, 0.0), (1.0, 1.0)])
    scale = min(abs(x1 - x0), abs(y1 - y0))
    return radius_px / scale if scale > 0 else 0.0


def _self_loop_geometry(x: float, y: float, radius: float, index: int = 0):
    """Return ``(path, label_xy)`` for a self-loop drawn above ``(x, y)``.

    The path is a cubic Bezier that starts and ends on the node boundary
    (points at distance ``radius`` from the centre) and arcs above the node,
    so the loop never crosses the node disc.  ``label_xy`` sits just above the
    loop apex, keeping the edge label adjacent to its own loop.
    """
    r = radius * (1.0 + 0.8 * index)
    start = (x - 0.6 * r, y + 0.8 * r)
    end = (x + 0.6 * r, y + 0.8 * r)
    control_left = (x - 2.0 * r, y + 2.4 * r)
    control_right = (x + 2.0 * r, y + 2.4 * r)
    path = Path(
        [start, control_left, control_right, end],
        [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4],
    )
    # Cubic Bezier apex at t=0.5: (start + 3*ctrl + 3*ctrl + end) / 8.
    apex_y = y + (0.8 + 6.0 * 2.4 + 0.8) / 8.0 * r
    label_xy = (x, apex_y + 0.3 * r)
    return path, label_xy


def plot_automaton(transitions: pd.DataFrame, min_prob: float = 0.0):
    """Draw a symbol-labelled directed graph of the ε-machine transitions.

    Parallel symbol-labelled transitions between the same states are drawn as
    offset arcs (not overwritten), and self-loops are drawn with explicit
    nonzero geometry so they are visible as loops.
    """
    import networkx as nx

    graph = automaton_graph(transitions, min_prob)

    fig, ax = plt.subplots(figsize=(6, 5))
    if graph.number_of_nodes() == 0:
        ax.text(0.5, 0.5, "no transitions", ha="center", va="center")
        ax.axis("off")
        return fig

    pos = nx.spring_layout(graph, seed=0)

    groups: dict[tuple[str, str], list] = defaultdict(list)
    for u, v, key in graph.edges(keys=True):
        groups[(u, v)].append(key)

    # Loops are sized from the node radius in data coordinates, which itself
    # depends on the axis limits.  Iterate the limits so every loop and its
    # label ends up inside the axes (text artists are not handled by
    # relim/autoscale, so they used to escape onto the figure title).
    xs = [point[0] for point in pos.values()]
    ys = [point[1] for point in pos.values()]
    pad = 0.25
    x0, x1 = min(xs) - 0.5, max(xs) + 0.5
    y0, y1 = min(ys) - 0.5, max(ys) + 0.5
    for _ in range(10):
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        radius = _node_radius_data(ax)
        points_x, points_y = [], []
        for x, y in pos.values():
            points_x.extend((x - radius, x + radius))
            points_y.extend((y - radius, y + radius))
        for (u, v), keys in groups.items():
            if u != v:
                continue
            for idx in range(len(keys)):
                path, label_xy = _self_loop_geometry(*pos[u], radius, idx)
                points_x.extend(path.vertices[:, 0])
                points_y.extend(path.vertices[:, 1])
                points_x.append(label_xy[0])
                points_y.append(label_xy[1])
        limits = (
            min(points_x) - pad,
            max(points_x) + pad,
            min(points_y) - pad,
            max(points_y) + pad,
        )
        converged = max(
            abs(new - old) for new, old in zip(limits, (x0, x1, y0, y1))
        ) < 1e-3
        x0, x1, y0, y1 = limits
        if converged:
            break
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    radius = _node_radius_data(ax)

    nx.draw_networkx_nodes(
        graph, pos, ax=ax, node_color="lightblue", node_size=NODE_SIZE
    )
    nx.draw_networkx_labels(graph, pos, ax=ax, font_weight="bold")

    for (u, v), keys in groups.items():
        if u == v:
            # Self-loop: explicit Bezier above the node with its label at the
            # apex, so the path never crosses the node disc.
            x, y = pos[u]
            for idx, key in enumerate(keys):
                data = graph[u][v][key]
                path, label_xy = _self_loop_geometry(x, y, radius, idx)
                arrow = mpatches.FancyArrowPatch(
                    path=path,
                    arrowstyle="->",
                    mutation_scale=14,
                    color="tab:gray",
                    lw=1.2,
                    shrinkA=0,
                    shrinkB=0,
                    zorder=2,
                )
                ax.add_patch(arrow)
                ax.text(
                    label_xy[0],
                    label_xy[1],
                    f"{data['symbol']}\n{data['probability']:.2f}",
                    ha="center",
                    va="bottom",
                    fontsize=7,
                )
        else:
            x0, y0 = pos[u]
            x1, y1 = pos[v]
            count = len(keys)
            for idx, key in enumerate(keys):
                data = graph[u][v][key]
                # Spread parallel regular edges around the straight line.
                rad = 0.15 * (idx - (count - 1) / 2.0)
                arrow = mpatches.FancyArrowPatch(
                    (x0, y0),
                    (x1, y1),
                    connectionstyle=f"arc3,rad={rad}",
                    arrowstyle="->",
                    mutation_scale=14,
                    color="tab:gray",
                    lw=1.2,
                    zorder=2,
                )
                ax.add_patch(arrow)
                xm, ym = (x0 + x1) / 2.0, (y0 + y1) / 2.0
                offset = 0.08 * (idx - (count - 1) / 2.0)
                ax.text(
                    xm + offset,
                    ym + offset + 0.03,
                    f"{data['symbol']}\n{data['probability']:.2f}",
                    ha="center",
                    va="center",
                    fontsize=7,
                )

    ax.axis("off")
    return fig


def _primary_fold(primary: dict) -> tuple[str, str, int]:
    """Pick the fold with the richest structure for illustration."""
    comparison = primary["model_comparison"]
    folds = comparison[comparison["predictor"] == "epsilon"]
    transition_counts = (
        primary["epsilon_transitions"]
        .groupby(["model_type", "material_type", "held_out_seed"])
        .size()
        .to_dict()
    )

    def key(row):
        return (
            row.class_count,
            transition_counts.get(
                (row.model_type, row.material_type, row.held_out_seed), 0
            ),
            row.model_type,
            row.material_type,
            row.held_out_seed,
        )

    best = max(folds.itertuples(index=False), key=key)
    return best.model_type, best.material_type, int(best.held_out_seed)


def _match(frame: pd.DataFrame, fold: tuple[str, str, int]) -> pd.DataFrame:
    model, material, seed = fold
    return frame[
        (frame["model_type"] == model)
        & (frame["material_type"] == material)
        & (frame["held_out_seed"] == seed)
    ]


def _save(fig, figures_dir, name):
    path = figures_dir / name
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return path


def plot_data_support(frame: pd.DataFrame, figures_dir) -> str:
    counts = frame["macrostate_filtered"].value_counts().reindex(ALPHABET, fill_value=0)
    changes = (
        frame.groupby("run_id")["macrostate_filtered"]
        .apply(lambda s: int((s.to_numpy()[1:] != s.to_numpy()[:-1]).sum()))
        .sort_values(ascending=False)
    )

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    axes[0].bar(range(len(ALPHABET)), [int(counts[s]) for s in ALPHABET])
    axes[0].set_xticks(range(len(ALPHABET)))
    axes[0].set_xticklabels(ALPHABET, rotation=30, ha="right")
    axes[0].set_ylabel("frames")
    axes[0].set_title("symbol support (18,000 frames)")
    for i, symbol in enumerate(ALPHABET):
        axes[0].text(i, counts[symbol], str(int(counts[symbol])), ha="center", va="bottom")

    axes[1].bar(range(len(changes)), changes.to_numpy())
    axes[1].set_xticks(range(len(changes)))
    axes[1].set_xticklabels(changes.index, rotation=90, fontsize=5)
    axes[1].set_ylabel("filtered changes")
    axes[1].set_title(f"within-run state changes (total {int(changes.sum())})")

    fig.suptitle("Team 3 data support")
    fig.tight_layout()
    return _save(fig, figures_dir, "data_support.png")


def plot_markov_heatmap(primary: dict, figures_dir) -> str:
    """Heatmap of one fold's precomputed Markov matrix (no refitting here)."""
    fold = _primary_fold(primary)
    matrix = _match(primary["markov_matrices"], fold)

    probabilities = np.full((len(ALPHABET), len(ALPHABET)), np.nan)
    counts = np.zeros((len(ALPHABET), len(ALPHABET)), dtype=int)
    source_index = {symbol: i for i, symbol in enumerate(ALPHABET)}
    target_index = {symbol: i for i, symbol in enumerate(ALPHABET)}
    for source, target, count, probability in zip(
        matrix["source"], matrix["target"], matrix["count"], matrix["probability"]
    ):
        i = source_index[source]
        j = target_index[target]
        probabilities[i, j] = probability
        counts[i, j] = int(count)

    fig, ax = plt.subplots(figsize=(6, 5))
    masked = np.ma.masked_invalid(probabilities)
    image = ax.imshow(masked, cmap="viridis", vmin=0.0, vmax=1.0)
    ax.set_xticks(range(len(ALPHABET)))
    ax.set_yticks(range(len(ALPHABET)))
    ax.set_xticklabels(ALPHABET, rotation=30, ha="right")
    ax.set_yticklabels(ALPHABET)
    ax.set_xlabel("next symbol")
    ax.set_ylabel("current symbol")
    for i in range(len(ALPHABET)):
        for j in range(len(ALPHABET)):
            if not np.isnan(probabilities[i, j]):
                ax.text(j, i, f"{counts[i, j]}", ha="center", va="center", color="white")
    fig.colorbar(image, ax=ax, label="smoothed probability")
    ax.set_title(f"Markov-1 transition probabilities (fold {fold}, alpha=0.5)")
    fig.tight_layout()
    return _save(fig, figures_dir, "markov_heatmaps.png")


def plot_future_distributions(primary: dict, figures_dir) -> str:
    fold = _primary_fold(primary)
    distributions = _match(primary["context_distributions"], fold)
    histories = sorted(distributions["history"].unique())

    fig, axes = plt.subplots(
        1, max(1, len(histories)), figsize=(3 * max(1, len(histories)), 4), squeeze=False
    )
    for ax, history in zip(axes[0], histories or [None]):
        if history is None:
            ax.text(0.5, 0.5, "no retained histories", ha="center", va="center")
            ax.axis("off")
            continue
        rows = distributions[distributions["history"] == history]
        ax.bar(rows["future"], rows["probability"])
        ax.set_title(f"history {history}\nsupport {int(rows['support'].iloc[0])}")
        ax.tick_params(axis="x", rotation=30)
        ax.set_ylim(0, 1)
    fig.suptitle(
        f"future distributions (k={PRIMARY_K}, h={PRIMARY_H}, min_count={PRIMARY_MIN_COUNT})\n"
        f"fold {fold}"
    )
    fig.tight_layout()
    return _save(fig, figures_dir, "future_distributions.png")


def plot_context_distances(primary: dict, figures_dir) -> str:
    fold = _primary_fold(primary)
    distances = _match(primary["context_distances"], fold)
    histories = sorted(
        set(distances["history_a"]) | set(distances["history_b"])
    )
    index = {h: i for i, h in enumerate(histories)}
    matrix = np.full((len(histories), len(histories)), np.nan)
    for history_a, history_b, distance in zip(
        distances["history_a"], distances["history_b"], distances["distance"]
    ):
        a, b = index[history_a], index[history_b]
        matrix[a, b] = matrix[b, a] = distance

    fig, ax = plt.subplots(figsize=(6, 5))
    image = ax.imshow(matrix, cmap="viridis", vmin=0.0, vmax=1.0)
    ax.set_xticks(range(len(histories)))
    ax.set_yticks(range(len(histories)))
    ax.set_xticklabels(histories, rotation=30, ha="right")
    ax.set_yticklabels(histories)
    fig.colorbar(image, ax=ax, label="total variation distance")
    ax.set_title(f"context distances (fold {fold})")
    fig.tight_layout()
    return _save(fig, figures_dir, "context_distances.png")


def plot_primary_automaton(primary: dict, figures_dir) -> str:
    fold = _primary_fold(primary)
    transitions = _match(primary["epsilon_transitions"], fold)[
        ["source", "symbol", "target", "count", "probability"]
    ]
    fig = plot_automaton(transitions)
    fig.suptitle(f"ε-machine approximation (fold {fold})", y=1.02)
    return _save(fig, figures_dir, "primary_automaton.png")


def plot_model_comparison(primary: dict, figures_dir) -> str:
    comparison = primary["model_comparison"]
    order = ["markov1", "context", "epsilon"]
    means = comparison.groupby("predictor")["log_loss"].mean().reindex(order)
    acc = comparison.groupby("predictor")["accuracy"].mean().reindex(order)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    axes[0].bar(order, means.to_numpy())
    for i, predictor in enumerate(order):
        values = comparison[comparison["predictor"] == predictor]["log_loss"]
        axes[0].scatter([i] * len(values), values, color="black", s=8, zorder=3)
    axes[0].set_ylabel("mean held-out log loss (nats)")
    axes[0].set_title("held-out log loss")

    axes[1].bar(order, acc.to_numpy())
    for i, predictor in enumerate(order):
        values = comparison[comparison["predictor"] == predictor]["accuracy"]
        axes[1].scatter([i] * len(values), values, color="black", s=8, zorder=3)
    axes[1].set_ylabel("held-out accuracy")
    axes[1].set_title("held-out accuracy")
    axes[1].set_ylim(0, 1)

    fig.suptitle("held-out model comparison (per-seed dots)")
    fig.tight_layout()
    return _save(fig, figures_dir, "model_comparison.png")


def plot_sensitivity(sensitivity: pd.DataFrame, figures_dir) -> str:
    # Markov log loss depends only on (k, h) — not on threshold or min_count —
    # so the reference is computed per k at the plotted horizon (h=1).
    markov = sensitivity[sensitivity["predictor"] == "markov1"]
    markov_h1 = markov[markov["h"] == PRIMARY_H].groupby("k")["log_loss"].mean()

    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    for ax, axis, fixed in (
        (axes[0], "threshold", {"min_count": PRIMARY_MIN_COUNT, "h": PRIMARY_H}),
        (axes[1], "min_count", {"threshold": PRIMARY_THRESHOLD, "h": PRIMARY_H}),
    ):
        subset = sensitivity[sensitivity["predictor"].isin(["context", "epsilon"])]
        for key, value in fixed.items():
            subset = subset[subset[key] == value]
        grouped = subset.groupby(["predictor", "k", axis])["log_loss"].mean().reset_index()
        for predictor, style in (("context", "-o"), ("epsilon", "-s")):
            for k in (1, 2, 3):
                rows = grouped[(grouped["predictor"] == predictor) & (grouped["k"] == k)]
                rows = rows.sort_values(axis)
                ax.plot(rows[axis], rows["log_loss"], style, label=f"{predictor} k={k}")
        for k in (1, 2, 3):
            ax.axhline(markov_h1[k], color="gray", linestyle=":", linewidth=1)
        ax.axhline(
            markov_h1[PRIMARY_K], color="gray", linestyle=":", label="markov1 (per k)"
        )
        ax.set_xlabel(axis)
        ax.set_ylabel("mean held-out log loss (nats)")
        ax.set_title(f"log loss vs {axis} (h={PRIMARY_H}, others at primary)")
        ax.legend(fontsize=7)
    fig.suptitle("sensitivity grid")
    fig.tight_layout()
    return _save(fig, figures_dir, "sensitivity.png")


def plot_synthetic_second_order(synthetic: pd.DataFrame, figures_dir) -> str:
    order = ["markov1", "context", "epsilon"]
    controls = ["constant", "markov1", "second_order"]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for ax, control in zip(axes, controls):
        subset = synthetic[synthetic["control"] == control]
        means = subset.groupby("predictor")["log_loss"].mean().reindex(order)
        ax.bar(order, means.to_numpy())
        for i, predictor in enumerate(order):
            values = subset[subset["predictor"] == predictor]["log_loss"]
            ax.scatter([i] * len(values), values, color="black", s=8, zorder=3)
        ax.set_title(control)
        ax.set_ylabel("mean held-out log loss (nats)")
    fig.suptitle("synthetic validation (second-order control recovers structure)")
    fig.tight_layout()
    return _save(fig, figures_dir, "synthetic_second_order.png")


def generate_figures(
    frame: pd.DataFrame,
    primary: dict,
    sensitivity: pd.DataFrame,
    stability: pd.DataFrame,
    synthetic: pd.DataFrame,
    figures_dir,
) -> list[str]:
    """Generate every Task-6 figure and return the list of written paths."""
    figures_dir.mkdir(parents=True, exist_ok=True)
    return [
        plot_data_support(frame, figures_dir),
        plot_markov_heatmap(primary, figures_dir),
        plot_future_distributions(primary, figures_dir),
        plot_context_distances(primary, figures_dir),
        plot_primary_automaton(primary, figures_dir),
        plot_model_comparison(primary, figures_dir),
        plot_sensitivity(sensitivity, figures_dir),
        plot_synthetic_second_order(synthetic, figures_dir),
    ]
