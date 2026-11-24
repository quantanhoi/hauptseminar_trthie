"""Symbol-labelled ε-machine automaton.

An edge is the causal event ``(E_t, Z_t) -> E_{t+1}``.  At index ``t`` the
source state comes from the ``k`` symbols before ``t``; the emitted symbol is
``sequence[t]``; and the target state comes from the history after appending
that symbol and truncating back to length ``k``.  Every sequence is scanned on
its own, so no edge ever spans a run boundary.

Unmapped histories stay explicit in the state-sequence table but emit and
receive no edges.  A mapped–unmapped–mapped stretch therefore has no bridging
edge.  Transition counts are observed events only: an unseen symbol/target pair
is omitted instead of being exported as a fabricated zero, and probabilities
normalize over every observed symbol/target count from the same source.
"""

from __future__ import annotations

from collections import Counter

import pandas as pd

TRANSITION_COLUMNS = ["source", "symbol", "target", "count", "probability"]
STATE_COLUMNS = ["index", "history", "state", "symbol", "mapped"]


def _validate_history_len(history_len: int) -> None:
    if history_len < 1:
        raise ValueError("history_len must be a positive integer")


def epsilon_state_sequence(
    sequence: list[str], history_len: int, mapping: dict
) -> pd.DataFrame:
    """Return one row per scored index ``t`` in ``range(k, len(sequence))``.

    ``history`` is the ``k`` symbols before ``t`` and is the exact key used by
    ``mapping``.  Unmapped histories are kept as missing ``state`` values with
    ``mapped=False``; the table never invents a class.
    """
    _validate_history_len(history_len)

    rows = []
    for index in range(history_len, len(sequence)):
        history = tuple(sequence[index - history_len : index])
        state = mapping.get(history)
        rows.append(
            {
                "index": index,
                "history": history,
                "state": state,
                "symbol": sequence[index],
                "mapped": state is not None,
            }
        )
    return pd.DataFrame(rows, columns=STATE_COLUMNS)


def labelled_epsilon_transitions(
    sequences: list[list[str]], history_len: int, mapping: dict
) -> pd.DataFrame:
    """Count ``(E_t, Z_t) -> E_{t+1}`` edges over independent sequences.

    Only adjacent positions whose source and updated-history target are both
    mapped contribute.  ``probability`` is ``count`` / all outgoing counts for
    that source, so each source row sums to 1 over its observed symbol/target
    pairs.
    """
    _validate_history_len(history_len)

    counts: Counter = Counter()
    for sequence in sequences:
        for index in range(history_len, len(sequence) - 1):
            source = mapping.get(tuple(sequence[index - history_len : index]))
            if source is None:
                continue
            target = mapping.get(
                tuple(sequence[index - history_len + 1 : index + 1])
            )
            if target is None:
                continue
            counts[(source, sequence[index], target)] += 1

    totals: Counter = Counter()
    for (source, _, _), count in counts.items():
        totals[source] += count

    rows = [
        {
            "source": source,
            "symbol": symbol,
            "target": target,
            "count": count,
            "probability": count / totals[source],
        }
        for (source, symbol, target), count in sorted(counts.items())
    ]
    return pd.DataFrame(rows, columns=TRANSITION_COLUMNS)
