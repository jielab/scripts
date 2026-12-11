"""Compare a paper output directory with the submitted CAD results and approved artwork."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd


def verify(folder, exact_images):
    with pd.ExcelFile(folder/"CAD_figure_data.xlsx") as book:
        windows = book.parse("windows").set_index("window")
        totals = windows.loc[["First year","First ten years","Full follow-up"],["N","prior"]]
        np.testing.assert_array_equal(totals, [[2383,589],[29124,3561],[42635,4193]])
        groups = book.parse("score_density").drop_duplicates("history").set_index("history")
        np.testing.assert_array_equal(groups.loc[["Prior CAD","No prior evidence"],"N"],[118,370])
        np.testing.assert_allclose(groups.loc[["Prior CAD","No prior evidence"],"median"],[.60,.37],rtol=0,atol=.005)
        adjusted = book.parse("first_year_effects").set_index("model").loc["Age, sex and lipid treatment"]
        np.testing.assert_allclose(adjusted[["OR","lower","upper"]].astype(float),[1.27,1.10,1.45],rtol=0,atol=.005)
        grad = book.parse("density_gradient").query("layer == 'met' and level >= 0").sort_values("level")
        np.testing.assert_allclose(100*grad.Brier,[7.16,5.09,4.34,3.89],rtol=0,atol=.005)
        np.testing.assert_allclose(100*grad.case_Brier,[76.36,81.55,82.52,85.39],rtol=0,atol=.005)
        counts = book.parse("bwas_panels").query("trait=='cvd_cad'").set_index("layer")
        np.testing.assert_array_equal(counts.loc[["prot","met","bbc"],["paired_change_q_lt_05","estimable_A_and_C"]],
                                      [[95,2909],[256,298],[36,57]])
        ldl = book.parse("bwas_priority").query("marker=='bb_LDL' and layer=='bbc' and trait=='cvd_cad'").iloc[0]
        np.testing.assert_allclose(ldl[["HR_A","HR_B","HR_C"]].astype(float),[.978,1.052,1.054],rtol=0,atol=.0005)
        np.testing.assert_allclose(ldl[["delta_logHR","delta_low","delta_high","random_p025","random_p975"]].astype(float),
                                   [.0751,.0711,.0791,-.0043,.0032],rtol=0,atol=.00005)
        if ldl.valid_draws!=100:
            raise ValueError("The submitted routine LDL result used 100 successful random refits")
    hashes=json.loads(Path(__file__).with_name("assets").joinpath("submission_sha256.json").read_text())
    different=[]
    for name, expected in hashes.items():
        with (folder/name).open("rb") as f:
            if hashlib.sha256(f.read()).hexdigest()!=expected:
                different.append(name)
    print("Submitted clinical counts, first-year score, match-count error and CAD BWAS benchmarks matched.")
    if different:
        msg="Raster files differ from the submitted files: "+", ".join(different)+". Check the plotting package and font versions."
        if exact_images:
            raise ValueError(msg)
        print(msg,file=sys.stderr)
    else:
        print(f"All {len(hashes)} submitted raster figures matched byte for byte.")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,required=True)
    parser.add_argument("--exact-images",action="store_true",help="Require identical image bytes as well as matching scientific benchmarks")
    args=parser.parse_args()
    verify(args.output_dir,args.exact_images)
