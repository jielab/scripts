"""Locate and validate the user-supplied manuscript tract images; never download."""
import hashlib
import os
from pathlib import Path

OXFORD = "https://www.fmrib.ox.ac.uk/ukbiobank/group_means/ukb/"
FILES = {
    "TractsSummed_Tracts1-27.nii.gz": (OXFORD, "b46dd2812a428cd0e0bcc6e1ddbaadf8e2eb60e355866db0089fcf5f69ecab9f"),
    "T1_T2FLAIR_fMRI.nii.gz": (OXFORD, "0a1f5c36f230bef1552a44a9a56c45e3f174d5c3b99e0a3b130672026ec6a4f3"),
    "MNI152_T1_1mm_brain_mask.nii.gz": (
        "https://raw.githubusercontent.com/Washington-University/HCPpipelines/master/global/templates/",
        "7f8b6d10e8dde84669e44164b991bb111573b73a83492148c8f682c6103952fe"),
}

def verified(folder):
    return all((folder / name).is_file() and
               hashlib.sha256((folder / name).read_bytes()).hexdigest() == digest
               for name, (_, digest) in FILES.items())

def locate():
    folders = [Path(os.environ["FLT_MRI_ATLAS"])/"ygb_tracts27",
               Path(os.environ["FLT_RESOURCE_DIR"])/"ygb_tracts27"]
    return next((p for p in folders if verified(p)), folders[-1])

if __name__ == "__main__":
    if not verified(locate()):
        raise SystemExit("Tract atlas missing or checksum mismatch: " + str(locate()))
    print("Tract atlas verified: " + str(locate()))
