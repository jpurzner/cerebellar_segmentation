"""
Colour unmixing of Allen developmental ISH images into counterstain and ISH signal.

Every P4 ISH section carries a yellow Feulgen-HP nuclear counterstain under the dark BCIP/NBT ISH
precipitate. In optical density (OD = -log(I / I_glass)) the two have distinct colour vectors:

  counterstain  (0.14, 0.27, 0.95)  measured on Chat sections (no cerebellar ISH signal)
  ISH           (0.58, 0.64, 0.50)  direction of the most red-absorbing dark pixels, the same within
                                    +-0.03 across Calb1, Pax6, Mbp, Neurod1, Gabra6, Cntn2, Gdf10

(normalised R, G, B OD; cosine between them about 0.73). Least squares onto the two vectors gives a
counterstain image that shows the layers whatever the gene does (the input for layer segmentation)
and an ISH image that is the gene's signal (the thing to quantify per layer).

The ISH channel carries a per-experiment background haze (non-zero even for Chat) and reads slightly
low where the counterstain is densest, so subtract a per-section baseline before comparing levels.
"""
from __future__ import annotations

import numpy as np

COUNTERSTAIN_OD = np.array([0.14, 0.27, 0.95])
ISH_OD = np.array([0.58, 0.64, 0.50])
_M = np.stack([COUNTERSTAIN_OD / np.linalg.norm(COUNTERSTAIN_OD), ISH_OD / np.linalg.norm(ISH_OD)], 1)
_PINV = np.linalg.pinv(_M)                     # 2 x 3


def optical_density(rgb: np.ndarray) -> np.ndarray:
    """Per-channel OD (H, W, 3) against the image's own glass brightness (99.5th percentile)."""
    a = rgb.astype(np.float32)
    white = np.percentile(a.reshape(-1, 3), 99.5, axis=0).clip(200, 255)
    return (-np.log(np.clip(a, 1, None) / white)).clip(0)


def unmix(rgb: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """RGB ISH image -> (counterstain, ish) concentration images, both >= 0."""
    od = optical_density(rgb)
    c = (od.reshape(-1, 3) @ _PINV.T).clip(0).reshape(*od.shape[:2], 2)
    return c[..., 0], c[..., 1]


def nuclear_density(rgb: np.ndarray, treatment: str) -> np.ndarray:
    """Signal-free nuclear stain image: unmixed counterstain for ISH, summed OD for Nissl."""
    if treatment.upper() == "NISSL":
        return optical_density(rgb).sum(-1)
    return unmix(rgb)[0]
