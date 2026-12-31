"""Audited changes to publication paths and resume checks, not estimation.

Keep actual code digests in every receipt. Only these builds are equivalent
for inference. No version wildcard, no waiver of any input or settings check.
"""
_SIDECAR_BUILD="5d19c72e00d59053e98c7de1a7c157cfb629549b940a251adfb1b261d20ae35f"
_STORAGE_ONLY={
    _SIDECAR_BUILD,  # correct .csx.tsv export; accept verified legacy sidecars
    "723a87e44cef275997edefd349e5c2a3e468251859fcb35d1b827d23d990ee75",  # repository build
    "bac89a57035a1c47454338c944d25b7145f556824506b3f24fcddfffabd52d4a",  # physical catalog build
    "0f656de8d63f11edea4522ae6ecef891aeb1cc7b76e2bfb5d2c4ac8144bdf1f7",  # gwas/*.csx.raw
    "214afdbb6673fa3c32e9a88881343b10185fe26f2a571f88631014f013dde912",  # content-based source checks
}


def sidecar_upgrade(planned,actual):
    """Allow only the exact exporter upgrade on an already running panel."""
    return (planned.get("code")=="214afdbb6673fa3c32e9a88881343b10185fe26f2a571f88631014f013dde912"
            and actual.get("code")==_SIDECAR_BUILD and compatible(planned,actual))


def compatible_builds(code):
    return sorted(_STORAGE_ONLY - {code}) if code in _STORAGE_ONLY else []


def equivalent_code(a,b):
    left,right=a.get("code"),b.get("code")
    return left==right or (left in _STORAGE_ONLY and right in _STORAGE_ONLY)


def compatible(a,b):
    if not isinstance(a,dict) or not isinstance(b,dict):return False
    if a==b:return True
    return (a.keys()==b.keys() and equivalent_code(a,b) and
            all(a[k]==b[k] for k in a if k!="code"))
