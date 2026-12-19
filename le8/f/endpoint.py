"""Original ICD-10 date with the official REF-only mask."""

import pandas as pd
import numpy as np


def classify(data, trait, cutoff):
    d = data.reset_index(drop=True)
    if d.eid.isna().any() or d.eid.astype(str).str.strip().eq("").any() or d.eid.duplicated().any():
        raise ValueError("Expected one row per participant with a valid eid")

    def dates(key):
        return pd.to_datetime(d[key], format="%Y-%m-%d", errors="coerce")

    def invalid(key):
        return d[key].notna() & dates(key).isna() | d.get("invalid_" + key, False)

    start, birth = dates("date_attend"), dates("birth_date")
    end = pd.concat(
        [dates("date_death"), dates("date_lost"), pd.Series(pd.Timestamp(cutoff), index=d.index)],
        axis=1,
    ).min(axis=1)
    valid = start.notna() & ((birth <= start) | birth.isna()) & (start <= end)
    for key in ("birth_date", "date_death", "date_lost"):
        valid &= ~invalid(key)

    def evidence(source):
        f = f"fod_{source}_{trait}"
        dt = dates(f)
        count = pd.to_numeric(d[f"cnt_{source}_{trait}"], errors="coerce")
        bad = invalid(f) | (dt < birth)
        # Missing date plus zero count is a documented negative. Missing both is unknown.
        unresolved = bad | (dt.isna() & (count.isna() | count.ne(0)))
        return dt, unresolved, dt.notna() & ~bad & dt.le(end)

    icd, icd_unknown, icd_pos = evidence("icd10")
    ref, ref_unknown, ref_pos = evidence("ref")
    ref_undated = ref_unknown & pd.to_numeric(d[f"cnt_ref_{trait}"], errors="coerce").gt(0)
    state = pd.Series(
        np.select(
            [
                ~valid,
                icd_unknown,
                (icd_pos & icd.le(start)) | (ref_pos & ref.le(start)),
                icd_pos,
                ref_pos,
                ref_undated,
                ref_unknown,
            ],
            [
                "invalid_followup",
                "uncertain_icd",
                "prevalent",
                "incident",
                "ref_only",
                "ref_only_undated",
                "uncertain_ref",
            ],
            default="control",
        ),
        index=d.index,
    )
    risk = state.isin(["incident", "control"])
    out = pd.DataFrame(
        {
            "eid": d.eid.astype(str),
            "icd": icd.where(state.isin(["prevalent", "incident"])),
            "icd_state": state,
            "icd_Yt2e": state.eq("incident").astype(float).where(risk),
            "icd_t2e": ((icd.where(state.eq("incident"), end) - start).dt.days / 365.25).where(
                risk
            ),
        }
    )
    return out
