import logging
import nibabel as nib
import numpy as np


def canonical_img(img):
    """Return image in canonical (RAS+) orientation"""
    return nib.as_closest_canonical(img)


def get_data(infile):
    """Load image and return data matrix in canonical (RAS+) orientation"""
    img = nib.load(infile)
    img = canonical_img(img)
    img_data = img.get_fdata()
    return img_data


def has_affine(img):
    """True if the header stores an orientation (sform or qform code > 0)."""
    try:
        _, sform_code = img.get_sform(coded=True)
        _, qform_code = img.get_qform(coded=True)
    except AttributeError:  # non-NIfTI formats always carry an affine
        return True
    return int(sform_code) > 0 or int(qform_code) > 0


def load_img_and_mask(img_file, mask_file):
    """
    Load the LC image and its marking with the SAME orientation.

    The mask is always placed on the image's affine before both are reoriented
    to RAS+, so left/right in the mask can never be interpreted differently
    from the image. In RAS+ orientation, increasing x = subject's right,
    increasing y = anterior (ventral in the brainstem), increasing z = superior.

    Raises ValueError if the mask cannot be matched to the image (different
    grid size, or a stored orientation that disagrees with the image's).
    Logs a warning if the mask has no stored orientation.

    Returns (img_data, mask_data, axcodes) where axcodes is the image's
    original storage orientation, e.g. ('R', 'A', 'S').
    """
    logger = logging.getLogger(__name__)
    img = nib.load(img_file)
    mask = nib.load(mask_file)
    if img.shape[:3] != mask.shape[:3]:
        raise ValueError("Mask dimensions {} do not match image dimensions {}".format(
            mask.shape[:3], img.shape[:3]))
    img_codes = nib.aff2axcodes(img.affine)
    if not has_affine(mask):
        logger.warning("Mask has no stored orientation; using the image's orientation ({})".format(
            "".join(img_codes)))
    else:
        mask_codes = nib.aff2axcodes(mask.affine)
        if mask_codes != img_codes:
            raise ValueError("Mask orientation {} does not match image orientation {}".format(
                "".join(mask_codes), "".join(img_codes)))
        if not np.allclose(mask.affine, img.affine, atol=0.01):
            logger.warning("Mask affine differs slightly from image affine; using the image's")
    mask_on_img = nib.Nifti1Image(np.rint(np.asanyarray(mask.dataobj)).astype(np.int16), img.affine)
    img_data = canonical_img(img).get_fdata()
    mask_data = np.asanyarray(canonical_img(mask_on_img).dataobj)
    return img_data, mask_data, img_codes
