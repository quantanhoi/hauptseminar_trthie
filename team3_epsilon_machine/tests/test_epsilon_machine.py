"""Symbol-labelled ε-machine automata.

An edge is the causal event ``(E_t, Z_t) -> E_{t+1}``: the state of the ``k``
symbols before ``t`` emits ``sequence[t]`` and lands in the state of the
history after appending that symbol and truncating back to length ``k``.
Unmapped histories stay in the state table but produce no edge, and sequences
are scanned independently so nothing bridges a run boundary or an unmapped gap.
"""

from __future__ import annotations

import pandas as pd
import pytest

from src.epsilon_machine import (
    epsilon_state_sequence,
    labelled_epsilon_transitions,
)

TRANSITION_COLUMNS = ["source", "symbol", "target", "count", "probability"]
STATE_COLUMNS = ["index", "history", "state", "symbol", "mapped"]


def _rows(frame):
    return [tuple(row) for row in frame.itertuples(index=False, name=None)]


def test_state_sequence_retains_unmapped_positions_and_pre_symbol_history():
    sequence = ["A", "A", "B", "A", "A", "B"]
    mapping = {("A", "A"): "E0", ("B", "A"): "E1"}

    frame = epsilon_state_sequence(sequence, history_len=2, mapping=mapping)

    assert list(frame.columns) == STATE_COLUMNS
    assert frame["index"].tolist() == [2, 3, 4, 5]
    assert frame["history"].tolist() == [
        ("A", "A"),
        ("A", "B"),
        ("B", "A"),
        ("A", "A"),
    ]
    states = frame["state"].tolist()
    assert states[0] == "E0" and pd.isna(states[1]) and states[2:] == ["E1", "E0"]
    assert frame["symbol"].tolist() == ["B", "A", "A", "B"]
    assert frame["mapped"].tolist() == [True, False, True, True]


def test_transition_uses_appended_symbol_and_truncated_updated_history():
    sequence = ["A", "A", "B", "B", "B", "A"]
    mapping = {("A", "A"): "E0", ("A", "B"): "E1", ("B", "B"): "E2"}

    frame = labelled_epsilon_transitions([sequence], history_len=2, mapping=mapping)

    assert list(frame.columns) == TRANSITION_COLUMNS
    assert _rows(frame) == [
        ("E0", "B", "E1", 1, 1.0),
        ("E1", "B", "E2", 1, 1.0),
        # Appending B to ("B", "B") and truncating keeps the same history.
        ("E2", "B", "E2", 1, 1.0),
    ]


def test_probabilities_normalize_over_symbol_and_target_counts_per_source():
    sequences = [
        ["A", "A", "B", "B", "A", "B"],
        ["A", "A", "B", "B", "A", "B"],
        ["A", "A", "B", "B"],
    ]
    mapping = {
        ("A", "A"): "E0",
        ("B", "B"): "E0",
        ("A", "B"): "E1",
        ("B", "A"): "E2",
    }

    frame = labelled_epsilon_transitions(sequences, history_len=2, mapping=mapping)

    assert _rows(frame) == [
        ("E0", "A", "E2", 2, 2 / 5),
        ("E0", "B", "E1", 3, 3 / 5),
        ("E1", "B", "E0", 2, 1.0),
    ]
    # E0's denominator is all five outgoing symbol/target counts, not one
    # per-symbol denominator (which would make both probabilities 1.0).
    totals = frame.groupby("source")["probability"].sum()
    assert totals.to_dict() == pytest.approx({"E0": 1.0, "E1": 1.0})


def test_sequences_are_independent_and_never_transition_across_runs():
    sequences = [["A", "A", "B", "B"], ["B", "B", "A", "A"]]
    mapping = {
        ("A", "A"): "E0",
        ("A", "B"): "E1",
        ("B", "B"): "E2",
        ("B", "A"): "E3",
    }

    frame = labelled_epsilon_transitions(sequences, history_len=2, mapping=mapping)

    edges = {(source, symbol, target) for source, symbol, target, _, _ in _rows(frame)}
    assert edges == {("E0", "B", "E1"), ("E2", "A", "E3")}
    # Concatenating the runs would invent these boundary edges.
    assert ("E1", "B", "E2") not in edges
    assert ("E2", "B", "E2") not in edges


def test_mapped_unmapped_mapped_gap_is_not_bridged():
    sequence = ["A", "A", "B", "A", "A", "B"]
    mapping = {("A", "A"): "E0", ("B", "A"): "E1"}  # ("A", "B") is unmapped

    frame = labelled_epsilon_transitions([sequence], history_len=2, mapping=mapping)

    assert _rows(frame) == [("E1", "A", "E0", 1, 1.0)]
    edges = {(source, symbol, target) for source, symbol, target, _, _ in _rows(frame)}
    assert ("E0", "B", "E1") not in edges  # would bridge E0 -> unmapped -> E1
    assert not any(source == "E0" for source, _, _ in edges)


def test_no_transition_when_either_endpoint_is_unmapped():
    sequence = ["A", "A", "B", "A"]
    mapping = {("A", "A"): "E0", ("B", "A"): "E0"}  # ("A", "B") is unmapped

    frame = labelled_epsilon_transitions([sequence], history_len=2, mapping=mapping)

    assert frame.empty
    assert list(frame.columns) == TRANSITION_COLUMNS


def test_constant_mapped_sequence_is_one_self_loop_with_probability_one():
    sequence = ["A"] * 6
    mapping = {("A", "A"): "E0"}

    states = epsilon_state_sequence(sequence, history_len=2, mapping=mapping)
    frame = labelled_epsilon_transitions([sequence], history_len=2, mapping=mapping)

    assert states["state"].tolist() == ["E0", "E0", "E0", "E0"]
    assert states["mapped"].all()
    assert _rows(frame) == [("E0", "A", "E0", 3, 1.0)]


def test_full_three_symbol_alphabet_retains_a_rare_transition():
    sequence = ["A", "B", "B", "B", "C", "A", "B"]
    mapping = {("A",): "E0", ("B",): "E1", ("C",): "E2"}

    frame = labelled_epsilon_transitions([sequence], history_len=1, mapping=mapping)

    assert _rows(frame) == [
        ("E0", "B", "E1", 1, 1.0),
        ("E1", "B", "E1", 2, 2 / 3),
        ("E1", "C", "E2", 1, 1 / 3),
        ("E2", "A", "E0", 1, 1.0),
    ]
    assert set(frame["symbol"]) == {"A", "B", "C"}
    rare = frame[frame["symbol"] == "C"].iloc[0]
    assert rare["count"] == 1
    # An absent outgoing edge is omitted, never exported as a zero count.
    assert (frame["count"] > 0).all()
    assert ("E0", "C") not in set(zip(frame["source"], frame["symbol"]))


def test_empty_and_short_inputs_yield_empty_frames_with_the_right_columns():
    for frame in (
        epsilon_state_sequence([], history_len=2, mapping={}),
        epsilon_state_sequence(["A", "A"], history_len=2, mapping={}),
    ):
        assert frame.empty
        assert list(frame.columns) == STATE_COLUMNS

    for frame in (
        labelled_epsilon_transitions([], history_len=2, mapping={}),
        labelled_epsilon_transitions([["A"]], history_len=2, mapping={}),
    ):
        assert frame.empty
        assert list(frame.columns) == TRANSITION_COLUMNS


def test_history_length_must_be_positive():
    with pytest.raises(ValueError):
        epsilon_state_sequence(["A", "B"], history_len=0, mapping={})
    with pytest.raises(ValueError):
        labelled_epsilon_transitions([["A", "B"]], history_len=0, mapping={})
