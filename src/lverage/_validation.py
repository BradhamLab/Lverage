"""Shared numeric validation helpers.

One rule set for every V2 module: a numeric parameter must be a real number
(``numbers.Real``, which includes NumPy floating and integer scalars), must
never be a ``bool``, must be finite, and must fall inside the stated bounds.
Every violation, including a value of the wrong type, raises ``ValueError``
with a message naming the parameter and the rejected value.
"""

import math
from numbers import Integral, Real


def _describe_bounds(minimum, maximum, min_inclusive, max_inclusive):
    parts = []
    if minimum is not None:
        parts.append(f"{'>=' if min_inclusive else '>'} {minimum}")
    if maximum is not None:
        parts.append(f"{'<=' if max_inclusive else '<'} {maximum}")
    return " and ".join(parts)


def _out_of_bounds(value, minimum, maximum, min_inclusive, max_inclusive):
    below = minimum is not None and (value < minimum if min_inclusive else value <= minimum)
    above = maximum is not None and (value > maximum if max_inclusive else value >= maximum)
    return below or above


def require_real(value, name, *, minimum=None, maximum=None,
                 min_inclusive=True, max_inclusive=True) -> float:
    """Return ``value`` as a ``float`` after checking it is a finite bounded real.

    Parameters
    ----------
    value : object
        Candidate value
    name : str
        Parameter name used in error messages
    minimum, maximum : float, optional
        Bounds; ``None`` leaves that side unbounded
    min_inclusive, max_inclusive : bool, optional
        Whether each bound is inclusive. Both default to ``True``.

    Returns
    -------
    float
        The validated value converted to a built-in ``float``

    Raises
    ------
    ValueError
        ``value`` is a ``bool``, is not a real number, is NaN or infinite, or
        is outside the bounds
    """

    bounds = _describe_bounds(minimum, maximum, min_inclusive, max_inclusive)
    expected = f"a finite number {bounds}".rstrip() if bounds else "a finite number"
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"{name} must be {expected}, got {value!r}")
    converted = float(value)
    if not math.isfinite(converted) or _out_of_bounds(
            converted, minimum, maximum, min_inclusive, max_inclusive):
        raise ValueError(f"{name} must be {expected}, got {value!r}")
    return converted


def require_integer(value, name, *, minimum=None, maximum=None) -> int:
    """Return ``value`` as an ``int`` after checking it is a bounded integer.

    Parameters
    ----------
    value : object
        Candidate value; ``numbers.Integral`` values such as NumPy integers
        are accepted. Floats, including integral floats like ``3.0``, are not.
    name : str
        Parameter name used in error messages
    minimum, maximum : int, optional
        Inclusive bounds; ``None`` leaves that side unbounded

    Returns
    -------
    int
        The validated value converted to a built-in ``int``

    Raises
    ------
    ValueError
        ``value`` is a ``bool``, is not an integer, or is outside the bounds
    """

    if minimum == 1 and maximum is None:
        expected = "a positive integer"
    else:
        bounds = _describe_bounds(minimum, maximum, True, True)
        expected = f"an integer {bounds}".rstrip() if bounds else "an integer"
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise ValueError(f"{name} must be {expected}, got {value!r}")
    converted = int(value)
    if _out_of_bounds(converted, minimum, maximum, True, True):
        raise ValueError(f"{name} must be {expected}, got {value!r}")
    return converted


def is_finite_real(value, *, minimum=None, maximum=None) -> bool:
    """Return whether ``value`` would pass :func:`require_real` with inclusive bounds.

    Used when parsing tool output, where a bad value means "skip this record
    and log a warning" rather than "raise".

    Parameters
    ----------
    value : object
        Candidate value
    minimum, maximum : float, optional
        Inclusive bounds; ``None`` leaves that side unbounded

    Returns
    -------
    bool
        ``True`` for a finite, non-``bool`` real number inside the bounds
    """

    try:
        require_real(value, "value", minimum=minimum, maximum=maximum)
    except ValueError:
        return False
    return True
