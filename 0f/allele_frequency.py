"""Allele-aligned AF calculations. Never infer joint counts from independent records."""
from math import isfinite


def checked_af(value):
    """Validate a supplied frequency without changing the source's stored precision."""
    f = float(value)
    if not 0 <= f <= 1:
        raise ValueError(f"AF must be finite and in [0,1]: {value}")
    return f


def alt_vector(value, n, *, missing, scalar=False):
    """Keep VCF ALT indices. Broadcast only a declared site-level scalar such as AN."""
    if value is None or value in missing:
        return [None]*n
    parts = value.split(",")
    if scalar and len(parts) == 1:
        parts *= n
    if len(parts) != n:
        raise ValueError(f"Expected {n} ALT-aligned values, got {len(parts)}")
    return [None if s in missing else s for s in parts]


def count_af(ac, an, where="record"):
    """One allele and its own called denominator. Preserves zero vs unknown."""
    if ac is not None and (not isfinite(ac) or ac < 0):
        raise ValueError(f"Invalid allele count at {where}: {ac}")
    if an is not None and (not isfinite(an) or an < 0):
        raise ValueError(f"Invalid called denominator at {where}: {an}")
    if ac is None or an is None:
        return None
    if ac > an:
        raise ValueError(f"AC>AN at {where}: AC={ac}, AN={an}")
    return ac / an if an else None


def joint_reference(acs, ans, *, verified):
    """Return REF AC, AF, AN only for a complete and verified joint count."""
    if not verified or not acs or len(acs) != len(ans) or len(set(ans)) != 1:
        return None
    an = ans[0]
    if any(count_af(ac, an) is None for ac in acs):
        return None
    ref = an - sum(acs)
    if ref < 0:
        return None
    return ref, count_af(ref, an), an


def diploid_af(ac, called):
    """Vectorized diploid hard-call AF after the caller selects samples and allele."""
    import numpy as np
    ac, n = np.broadcast_arrays(np.asarray(ac, dtype=float), np.asarray(called, dtype=float))
    if not (np.isfinite(ac) & np.isfinite(n) & (n >= 0) & (ac >= 0) & (ac <= 2*n)).all():
        raise ValueError("Invalid diploid allele count or number called")
    return np.divide(ac, 2*n, out=np.full(ac.shape, np.nan), where=n > 0)


def diploid_percent(dosage):
    """Per-person allele fractions in percentage points, before study-specific weights."""
    import numpy as np
    d = np.asarray(dosage, dtype=float)
    if not ((d >= 0) & (d <= 2)).all():
        raise ValueError("Uncalled or incompatible diploid dosage")
    return 50.0 * d
