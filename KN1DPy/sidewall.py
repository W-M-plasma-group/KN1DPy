import numpy as np


def sidewall_collision_frequency(
    vr: np.ndarray, nvx: int, pipe_diameter: np.ndarray
) -> np.ndarray:
    """Return the side-wall collision rate for each velocity and position."""
    gamma_wall = np.zeros((vr.size, nvx, pipe_diameter.size))
    np.divide(
        2 * vr[:, None, None],
        pipe_diameter[None, None, :],
        out=gamma_wall,
        where=(pipe_diameter > 0)[None, None, :],
    )
    return gamma_wall
