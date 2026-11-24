"""Matplotlib figures for the Team 3 experiment.

Every figure is drawn with the ``Agg`` backend so notebook and CLI generation
stay headless.  Figures render only precomputed results; no fitting happens
here.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from .baselines import fit_markov1, markov_transition_counts  # noqa: E402
from .pipeline import ALPHABET, run_sequences  # noqa: E402

PRIMARY_K = 2
PRIMARY_H = 1
PRIMARY_THRESHOLD = 0.1
PRIMARY_MIN_COUNT = 5


def plot_automaton(transitions: pd.DataFrame, min_prob: float = 0.0):
    """Draw a symbol-labelled directed graph of the ε-machine transitions.

    ``transitions`` has columns ``source, symbol, target, count, probability``.
    Edges with ``probability < min_prob`` are omitted.  Self-loops are drawn as
    arcs so persistent states stay readable.
    """
    import networkx as nx

    graph = nx.DiGraph()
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

    fig, ax = plt.subplots(figsize=(6, 5))
    if graph.number_of_nodes() == 0:
        ax.text(0.5, 0.5, "no transitions", ha="center", va="center")
        ax.axis("off")
        return fig

    pos = nx.spring_layout(graph, seed=0)
    nx.draw_networkx_nodes(graph, pos, ax=ax, node_color="lightblue", node_size=1400)
    nx.draw_networkx_labels(graph, pos, ax=ax, font_weight="bold")

    self_edges = [(u, v) for u, v in graph.edges() if u == v]
    regular_edges = [(u, v) for u, v in graph.edges() if u != v]
    nx.draw_networkx_edges(
        graph, pos, ax=ax, edgelist=regular_edges, arrows=True,
        arrowstyle="->", connectionstyle="arc3,rad=0.1",
    )
    nx.draw_networkx_edges(
        graph, pos, ax=ax, edgelist=self_edges, arrows=True,
        arrowstyle="->", connectionstyle="arc3,rad=0.3",
    )
    labels = {
        (u, v): f"{data['symbol']}\n{data['probability']:.2f}"
        for u, v, data in graph.edges(data=True)
    }
    nx.draw_networkx_edge_labels(graph, pos, ax=ax, edge_labels=labels, font_size=7)
    ax.axis("off")
    fig.tight_layout()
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


def plot_markov_heatmap(frame: pd.DataFrame, figures_dir) -> str:
    sequences = list(run_sequences(frame).values())
    counts = markov_transition_counts(sequences)
    model = fit_markov1(sequences, list(ALPHABET), alpha=0.5)

    matrix = np.zeros((len(ALPHABET), len(ALPHABET)))
    count_matrix = np.zeros((len(ALPHABET), len(ALPHABET)), dtype=int)
    for i, source in enumerate(ALPHABET):
        row = model.get(source)
        if row is None:
            continue
        for j, target in enumerate(ALPHABET):
            matrix[i, j] = row[target]
            count_matrix[i, j] = counts.get(source, {}).get(target, 0)

    fig, ax = plt.subplots(figsize=(6, 5))
    image = ax.imshow(matrix, cmap="viridis", vmin=0.0, vmax=1.0)
    ax.set_xticks(range(len(ALPHABET)))
    ax.set_yticks(range(len(ALPHABET)))
    ax.set_xticklabels(ALPHABET, rotation=30, ha="right")
    ax.set_yticklabels(ALPHABET)
    ax.set_xlabel("next symbol")
    ax.set_ylabel("current symbol")
    for i in range(len(ALPHABET)):
        for j in range(len(ALPHABET)):
            ax.text(j, i, f"{count_matrix[i, j]}", ha="center", va="center", color="white")
    fig.colorbar(image, ax=ax, label="smoothed probability")
    ax.set_title("Markov-1 transition probabilities (all 18 runs, alpha=0.5)")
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
    markov_ll = sensitivity[sensitivity["predictor"] == "markov1"]["log_loss"].mean()

    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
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
        ax.axhline(markov_ll, color="gray", linestyle="--", label="markov1")
        ax.set_xlabel(axis)
        ax.set_ylabel("mean held-out log loss (nats)")
        ax.set_title(f"log loss vs {axis} (others fixed at primary)")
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
        plot_markov_heatmap(frame, figures_dir),
        plot_future_distributions(primary, figures_dir),
        plot_context_distances(primary, figures_dir),
        plot_primary_automaton(primary, figures_dir),
        plot_model_comparison(primary, figures_dir),
        plot_sensitivity(sensitivity, figures_dir),
        plot_synthetic_second_order(synthetic, figures_dir),
    ]
